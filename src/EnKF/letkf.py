"""Deterministic LETKF, unnormalised anomalies and physical diagonal R.

No model or MPI dependencies. Radius is the outer zero-weight cutoff.
"""
from dataclasses import dataclass
import numpy as np


def taper_weights(distance, radius, policy="gaspari_cohn"):
    distance = np.asarray(distance, dtype=float)
    if not np.isfinite(radius) or radius <= 0 or np.any(~np.isfinite(distance)) or np.any(distance < 0):
        raise ValueError("finite nonnegative distances and positive radius required")
    r = 2 * distance / radius
    if policy == "top_hat":
        return (distance < radius).astype(float)
    if policy != "gaspari_cohn":
        raise ValueError(f"unsupported LETKF taper {policy!r}")
    out = np.zeros_like(r)
    a = r[r <= 1]
    out[r <= 1] = 1 - 5*a*a/3 + 5*a**3/8 + a**4/2 - a**5/4
    mask = (r > 1) & (r < 2)
    a = r[mask]
    out[mask] = 4 - 5*a + 5*a*a/3 + 5*a**3/8 - a**4/2 + a**5/12 - 2/(3*a)
    return np.clip(out, 0, 1)


@dataclass
class LETKFProducts:
    gram: np.ndarray
    rhs: np.ndarray
    observation_rows: int = 0

    @classmethod
    def zeros(cls, number_of_members):
        n = int(number_of_members)
        if n < 2:
            raise ValueError("LETKF requires at least two members")
        return cls(np.zeros((n, n)), np.zeros(n))

    def add_chunk(self, forecast_observations, values, variances, weights=None):
        y = np.asarray(forecast_observations, dtype=float)
        d = np.asarray(values, dtype=float)
        v = np.asarray(variances, dtype=float)
        w = np.ones(d.shape) if weights is None else np.asarray(weights, dtype=float)
        if y.shape != (d.size, self.rhs.size) or d.ndim != 1 or v.shape != d.shape or w.shape != d.shape:
            raise ValueError("observation values, diagonal variances, weights and member columns must align")
        if any(np.any(~np.isfinite(a)) for a in (y, d, v, w)) or np.any(v <= 0) or np.any((w < 0) | (w > 1)):
            raise ValueError("finite observations, positive physical variances and taper weights in [0,1] required")
        b = y - y.mean(axis=1, keepdims=True)
        innovation = d - y.mean(axis=1)
        precision = w / v
        with np.errstate(over="raise", invalid="raise"):
            self.gram += b.T @ (precision[:, None] * b)
            self.rhs += b.T @ (precision * innovation)
        self.observation_rows += int(np.count_nonzero(w))

    def transform(self):
        n = self.rhs.size
        if not np.all(np.isfinite(self.gram)) or not np.all(np.isfinite(self.rhs)):
            raise ValueError("nonfinite LETKF sufficient statistics")
        if not self.observation_rows:
            return np.eye(n)
        q = np.eye(n) - np.ones((n, n))/n
        gram = q @ ((self.gram + self.gram.T)/2) @ q
        eigenvalues, vectors = np.linalg.eigh(gram)
        # Only tolerate negative eigenvalues consistent with float64 roundoff.
        tol = 64*np.finfo(float).eps*n*max(1., np.max(np.abs(eigenvalues)))
        if eigenvalues.min() < -tol:
            raise ValueError("LETKF Gram matrix is not positive semidefinite")
        c = (n - 1) + np.maximum(eigenvalues, 0)
        mean = q @ (vectors @ ((vectors.T @ (q @ self.rhs))/c))
        sqrt = (vectors * np.sqrt((n - 1)/c)) @ vectors.T
        return np.ones((n, n))/n + mean[:, None] + q @ sqrt @ q


def analyze(forecast, forecast_observations, values, variances, weights=None):
    """Serial reference. Evaluate nonlinear H member-wise before calling."""
    x = np.asarray(forecast, dtype=float)
    if x.ndim != 2 or not np.all(np.isfinite(x)):
        raise ValueError("finite state rows by member columns required")
    products = LETKFProducts.zeros(x.shape[1])
    products.add_chunk(forecast_observations, values, variances, weights)
    return x @ products.transform()
