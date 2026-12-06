import numpy as np
from scipy.optimize import minimize
from .block_tools import *
from scipy.stats import gaussian_kde
from scipy.stats import norm


class BlockAnalysis:

    def __init__(self, x, multi=1, weights=None, bias=None, T=None, interval_low=None, interval_up=None, dt=1):
        self.multi = multi
        self.x = check(x, self.multi)
        self.w = weights

        self.interval = [self.x.min(), self.x.max()]
        if (interval_low is not None) and (self.x.min() < interval_low):
            self.interval[0] = interval_low
        if (interval_up is not None) and (self.x.max() > interval_up):
            self.interval[1] = interval_up

        if (self.w is None) and (bias is not None):
            bias -= np.max(bias)
            self.kbT = 0.008314463*T
            self.w = np.exp(bias/(self.kbT))
            self.w = check(self.w, self.multi)

        if self.w is None:
            self.stat = blocking(self.x, self.multi)
            self.av = self.x.mean()
            self.w = np.full(len(self.x), 1)
        else:
            self.kbT = 0.008314463*T
            self.w /= self.w.sum()
            self.stat = fblocking(self.x, self.w, self.kbT,
                                  self.multi, self.interval)

        self.stat[..., 0] *= dt