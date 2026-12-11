"""Statistics of the original RNA processing, as R computes them (spec 11, step 2).

Each function ports one R function used by the original notebooks
(``Scripts/Profiles/Fumia_*_profiles.Rmd``, commit ``87db279``): quantiles of
type 7, ``mad``, ``moments::kurtosis``, the peak of ``density()``, and a
two-component Gaussian mixture with equal variances as ``Mclust(x, G = 2,
modelNames = "E")`` fits it on univariate data. The dip test is the ``diptest``
package, which uses R's p-value table.

All functions take the non-missing values of one gene as a 1-D float array.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

MAD_CONSTANT = 1.4826  # R's mad() default
EM_TOLERANCE = 1e-5  # mclust emControl()$tol[1]: relative change of the log-likelihood
EM_MAX_ITERATIONS = 100_000
_DENSITY_POINTS = 512  # density(): n
_DENSITY_CUT = 3  # density(): cut
_SQRT_EPS = float(np.sqrt(np.finfo(float).eps))


def quantile(x: np.ndarray, q: float) -> float:
    """R's ``quantile(x, q)`` (type 7)."""
    return float(np.quantile(x, q))


def mad(x: np.ndarray) -> float:
    """R's ``mad(x)``: median absolute deviation, scaled by 1.4826."""
    return MAD_CONSTANT * float(np.median(np.abs(x - np.median(x))))


def kurtosis(x: np.ndarray) -> float:
    """``moments::kurtosis(x)``: n Σ(x − x̄)⁴ / (Σ(x − x̄)²)², not bias-corrected."""
    deviations = x - x.mean()
    squares = float(np.sum(deviations**2))
    return len(x) * float(np.sum(deviations**4)) / squares**2


def bw_nrd0(x: np.ndarray) -> float:
    """R's ``bw.nrd0(x)``: Silverman's rule of thumb."""
    if len(x) < 2:
        raise ValueError("need at least 2 data points")
    hi = float(np.std(x, ddof=1))
    lo = min(hi, (quantile(x, 0.75) - quantile(x, 0.25)) / 1.34)
    if not lo:
        lo = hi or abs(float(x[0])) or 1.0
    return 0.9 * lo * len(x) ** -0.2


def density_peak(x: np.ndarray) -> float:
    """``den$x[which.max(den$y)]`` for ``den <- density(x)``, with R's defaults.

    Ports ``density.default`` (Gaussian kernel, ``bw.nrd0``, 512 points,
    ``cut = 3``): linear binning (``BinDist``), FFT convolution, then linear
    interpolation onto the output grid.
    """
    n = _DENSITY_POINTS
    bw = bw_nrd0(x)
    start, stop = float(x.min()) - _DENSITY_CUT * bw, float(x.max()) + _DENSITY_CUT * bw
    lo, up = start - 4 * bw, stop + 4 * bw

    # BinDist: weights 1/length(x) on a grid of n points, in an array of 2n.
    binned = np.zeros(2 * n)
    position = (x - lo) / ((up - lo) / (n - 1))
    index = np.floor(position).astype(int)
    fraction = position - index
    weight = 1.0 / len(x)
    inside = (index >= 0) & (index <= n - 2)
    np.add.at(binned, index[inside], weight * (1 - fraction[inside]))
    np.add.at(binned, index[inside] + 1, weight * fraction[inside])
    np.add.at(binned, np.zeros(int(np.sum(index == -1)), dtype=int), weight * fraction[index == -1])
    last = index == n - 1
    np.add.at(binned, index[last], weight * (1 - fraction[last]))

    kernel = np.linspace(0, 2 * (up - lo), 2 * n)
    kernel[n + 1:] = -kernel[n - 1:0:-1]
    kernel = np.exp(-0.5 * (kernel / bw) ** 2) / (bw * np.sqrt(2 * np.pi))
    smoothed = np.fft.ifft(np.fft.fft(binned) * np.conj(np.fft.fft(kernel))).real[:n]
    smoothed = np.maximum(smoothed, 0)

    grid = np.linspace(start, stop, n)
    values = np.interp(grid, np.linspace(lo, up, n), smoothed)
    return float(grid[int(np.argmax(values))])


# ---------------------------------------------------------------------------
# Two-component Gaussian mixture with equal variances (Mclust "E", G = 2)
# ---------------------------------------------------------------------------


@dataclass(frozen=True, eq=False)
class Mixture:
    """A fitted mixture, as ``Mclust`` returns it. Component 0 is the one it labels 1.

    ``Mclust`` may report the parameters of one more M-step after EM has
    stopped, but keeps the posteriors of the last E-step (``mc$z``). Both are
    kept: the parameters give the bimodality index and ``predict``, ``z`` gives
    ``mc$classification`` and ``mc$uncertainty``.
    """

    proportions: tuple[float, float]
    means: tuple[float, float]
    variance: float
    loglik: float
    iterations: int
    z: np.ndarray  # n x 2 posteriors of the fitted values, in their order

    def posterior(self, x: np.ndarray) -> np.ndarray:
        """``predict(mc, x)$z``: n x 2 probabilities of each component, from the parameters."""
        log_density = (
            np.log(np.asarray(self.proportions))
            - 0.5 * np.log(2 * np.pi * self.variance)
            - (x[:, None] - np.asarray(self.means)) ** 2 / (2 * self.variance)
        )
        log_density -= log_density.max(axis=1, keepdims=True)
        z = np.exp(log_density)
        return z / z.sum(axis=1, keepdims=True)

    @property
    def bimodality_index(self) -> float:
        """Wang et al. 2009: δ √(π(1 − π)), δ = |μ₂ − μ₁| / σ."""
        delta = abs(self.means[1] - self.means[0]) / np.sqrt(self.variance)
        pi = self.proportions[0]
        return float(delta * np.sqrt(pi * (1 - pi)))


def qclass(x: np.ndarray, k: int = 2) -> np.ndarray:
    """``mclust::qclass(x, k)``: groups 0..k-1 cut at quantiles, Mclust's univariate start."""
    q = np.array([np.nan])
    n = k
    while len(q) < k + 1:
        n += 1
        q = np.unique(np.quantile(x, np.linspace(0, 1, n)))  # unique() keeps order: already sorted
    if len(q) > k + 1:
        extra = len(q) - k - 1
        q = np.delete(q, np.argsort(np.diff(q), kind="stable")[:extra])
    q[0] = x.min() - _SQRT_EPS
    q[-1] = x.max() + _SQRT_EPS
    groups = np.full(len(x), -1)
    for i in range(k):
        groups[(x >= q[i]) & (x < q[i + 1])] = i
    return groups


def fit_mixture(x: np.ndarray) -> Mixture | None:
    """Fit ``Mclust(x, G = 2, modelNames = "E")``; ``None`` where Mclust gives no model.

    EM starts from the ``qclass`` partition with an M-step and stops when the
    log-likelihood changes by less than 1e-5 relative to ``1 + |loglik|``, as
    mclust's ``me``. Then, as ``Mclust`` does (``summaryMclustBIC``, mclust
    6.0.0), one more M-step replaces the parameters when the proportions differ
    from the mean posteriors: ``sum((pro - colMeans(z))^2) > sqrt(eps)``.
    """
    if len(x) < 3 or np.ptp(x) == 0:
        return None
    groups = qclass(x, 2)
    z = np.stack([groups == 0, groups == 1], axis=1).astype(float)
    if np.any(z.sum(axis=0) == 0):
        return None
    previous = np.inf
    loglik = -np.inf
    iteration = 0
    while iteration < EM_MAX_ITERATIONS:
        iteration += 1
        weights = z.sum(axis=0)
        proportions = weights / len(x)
        means = (z * x[:, None]).sum(axis=0) / weights
        variance = float((z * (x[:, None] - means) ** 2).sum() / len(x))
        if not variance > np.finfo(float).eps or np.any(proportions <= 0):
            return None  # singular: Mclust returns no model
        log_density = (
            np.log(proportions) - 0.5 * np.log(2 * np.pi * variance) - (x[:, None] - means) ** 2 / (2 * variance)
        )
        top = log_density.max(axis=1, keepdims=True)
        log_total = top[:, 0] + np.log(np.exp(log_density - top).sum(axis=1))
        loglik = float(log_total.sum())
        z = np.exp(log_density - log_total[:, None])
        if abs(loglik - previous) / (1 + abs(loglik)) < EM_TOLERANCE:
            break
        previous = loglik
    if float(np.sum((proportions - z.mean(axis=0)) ** 2)) > _SQRT_EPS:
        weights = z.sum(axis=0)
        proportions = weights / len(x)
        means = (z * x[:, None]).sum(axis=0) / weights
        variance = float((z * (x[:, None] - means) ** 2).sum() / len(x))
    return Mixture(
        proportions=(float(proportions[0]), float(proportions[1])),
        means=(float(means[0]), float(means[1])),
        variance=variance,
        loglik=loglik,
        iterations=iteration,
        z=z,
    )
