"""Replica-aware weighted block-averaging error of a mean, extrapolated with a two-exponential fit.

References
----------
Block averaging: H. Flyvbjerg and H. G. Petersen, J. Chem. Phys. 91, 461 (1989), doi:10.1063/1.457480.
Two-exponential fit of the blocking curve: B. Hess, J. Chem. Phys. 116, 209 (2002), doi:10.1063/1.1421362.
Weighted block standard error (weighted variance over M_eff): M. Invernizzi, P. M. Piaggi and M. Parrinello,
    Phys. Rev. X 10, 041034 (2020), Appendix A, doi:10.1103/PhysRevX.10.041034.
"""

import warnings

import numpy as np
from scipy.optimize import curve_fit


def trimmed_length(length, min_divisors=20, max_trim=101):
    """Longest length <= `length`, dropping at most `max_trim` frames, with at least `min_divisors` divisors."""
    for m in range(length, max(length - max_trim - 1, 0), -1):
        if sum(m % d == 0 for d in range(1, m + 1)) >= min_divisors:
            return m
    return length


def block_model(b, sigma, tau1, tau2, alpha, n):
    """Two-exponential blocking curve f(b) of Hess (2002); b, tau1, tau2 and n in frames."""
    b = np.maximum(np.asarray(b, dtype=float), 1e-8)
    # Clipping the exponent avoids overflow when the fit tries extreme times
    e1 = alpha * (tau1 * (np.expm1(np.clip(-b / tau1, -700, 700)) * (tau1 / b) + 1))
    e2 = (1 - alpha) * (tau2 * (np.expm1(np.clip(-b / tau2, -700, 700)) * (tau2 / b) + 1))
    return sigma * np.sqrt(np.clip((2 / n) * (e1 + e2), 0, np.inf))


def plateau(sigma, tau1, tau2, alpha, n):
    """Limit of block_model for b -> infinity (NaN if the fit makes it imaginary)."""
    v = (2 / n) * (alpha * tau1 + (1 - alpha) * tau2)
    return sigma * np.sqrt(v) if v >= 0 else np.nan


class Error:
    """Weighted block standard error of the mean of every column, extrapolated to its plateau."""

    def __init__(self, max_ratio=3.0, min_divisors=20, min_blocks=10, verbose=False):
        self.max_ratio = max_ratio
        self.min_divisors = min_divisors
        self.min_blocks = min_blocks
        self.verbose = verbose

    def fit_predict(self, data, weights=None, n_reps=None):
        """Error of the weighted mean of each column of `data` (frames x columns, `n_reps` equal-length replicas)."""
        self._blocking(data, weights, n_reps)
        self._fit()
        return self.f_inf_

    def _blocking(self, data, weights, n_reps):
        """Blocking curve SE(m) of every column, from weighted block averages."""
        X = np.asarray(data, dtype=float)
        X = X.reshape(len(X), -1)
        self.n_data = X.shape[1]
        w = np.ones(len(X)) if weights is None else np.asarray(weights, dtype=float).ravel()
        R = 1 if n_reps is None else int(n_reps)
        if len(w) != len(X) or len(X) % R:
            raise ValueError("data and weights need the same number of frames, divisible by n_reps")
        L = len(X) // R

        # Trimming every replica once to a length with many divisors lets every block length use the same frames
        n = trimmed_length(L, self.min_divisors)
        self.trim_, self._rep_len = L - n, n
        X, w = X.reshape(R, L, self.n_data)[:, :n], w.reshape(R, L)[:, :n]
        if w.sum() <= 0:
            raise ValueError("all weights are zero")
        w = w / w.sum()

        # Blocks never cross replicas, and lengths that leave fewer than min_blocks blocks are too noisy
        self._blocks = np.array([m for m in range(1, n + 1) if n % m == 0 and R * (n // m) >= self.min_blocks])
        self.mean_ = np.einsum("rt,rtc->c", w, X)
        wX = w[..., None] * X

        se, m_eff = [], []
        for m in self._blocks:
            W = w.reshape(R, -1, m).sum(axis=2).ravel()
            A = wX.reshape(R, -1, m, self.n_data).sum(axis=2).reshape(-1, self.n_data)
            # Zero-weight blocks (e.g. excluded frames) carry no information
            A, W = A[W > 0], W[W > 0]
            omega = W / W.sum()
            S2 = np.sum(omega ** 2)
            if S2 >= 1:
                se.append(np.full(self.n_data, np.nan))
            else:
                # Weighted variance of the block means over the effective number of blocks 1/S2 (Invernizzi 2020, App. A)
                var = np.sum(omega[:, None] * (A / W[:, None] - self.mean_) ** 2, axis=0) / (1 - S2)
                se.append(np.sqrt(var * S2))
            m_eff.append(1 / S2)
        self.all_errors_ = np.array(se)
        self.n_eff_blocks_ = np.array(m_eff)

    def _fit(self):
        """Fit the two-exponential model to the blocking curve of every column and take its plateau."""
        n, b = self._rep_len, self._blocks.astype(float)
        # A blocking curve cannot fall with block length, so dips (rare events, unequal weights) are noise
        self.curve_fitted_ = np.maximum.accumulate(np.nan_to_num(self.all_errors_), axis=0)
        self.fit_params_ = np.full((self.n_data, 4), np.nan)
        self.fit_status_ = np.full(self.n_data, "flat", dtype="<U7")
        # Columns without a usable fit report the last point of the curve (one block per replica)
        self.f_inf_fit_ = self.curve_fitted_[-1].copy()
        self.f_n_ = self.curve_fitted_[-1].copy()

        for i, y in enumerate(self.curve_fitted_.T):
            # A constant curve (e.g. a residue never in a beta-sheet) has nothing to fit
            if np.ptp(y) == 0:
                continue
            model = lambda bb, s, t1, t2, a: block_model(bb, s, t1, t2, a, n)
            try:
                with warnings.catch_warnings(), np.errstate(all="ignore"):
                    warnings.simplefilter("ignore")
                    p, _ = curve_fit(model, b, y, maxfev=20000)
                    # Refit within the bounds of Hess (2002) if the fit breaks them
                    if not (np.all(p[:3] >= 0) and 0 <= p[3] <= 1):
                        p, _ = curve_fit(model, b, y, p0=[1, 1, 1, 1], bounds=([0, 0, 0, 0], [np.inf, np.inf, np.inf, 1]),
                                         maxfev=20000)
            except (RuntimeError, ValueError):
                self.fit_status_[i] = "failed"
                continue
            self.fit_params_[i] = p
            fitted, finf = block_model(b, *p, n), plateau(*p, n)
            # An error must be finite and non-negative
            if not (np.all(np.isfinite(fitted)) and np.all(fitted >= 0) and np.isfinite(finf) and finf >= 0):
                self.fit_status_[i] = "invalid"
                continue
            self.fit_status_[i] = "ok"
            self.f_inf_fit_[i], self.f_n_[i] = finf, fitted[-1]

        # f_inf / f_n > sqrt(e) needs a correlation time longer than a replica; beyond max_ratio the extrapolation is not trusted
        self.f_inf_replaced_ = (self.fit_status_ == "ok") & (self.f_inf_fit_ > self.max_ratio * self.f_n_)
        self.f_inf_ = np.where(self.f_inf_replaced_, self.f_n_, self.f_inf_fit_)
        if self.verbose:
            status, count = np.unique(self.fit_status_, return_counts=True)
            print(f"fit status {dict(zip(status.tolist(), count.tolist()))}, f_inf replaced by f_n: {int(self.f_inf_replaced_.sum())}")
