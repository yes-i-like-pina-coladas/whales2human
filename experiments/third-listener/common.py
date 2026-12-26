"""Small common fits. All scale estimates and coefficients use training rows only."""

from pathlib import Path
from hashlib import sha256
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

E = Path(__file__).resolve().parents[1]


def verified(path, digest):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"input differs: {path.name}")
    return path


def predict(x, y, test, binary=True):
    x, y, test = map(lambda a: np.asarray(a, float), (x, y, test))
    assert np.isfinite(x).all() and np.isfinite(y).all() and np.isfinite(test).all()
    mu, sd = x.mean(0), x.std(0)
    keep = sd > 1e-10
    z, q = [(v[:, keep] - mu[keep]) / sd[keep] for v in (x, test)]
    if not binary:
        return y.mean() + q @ np.linalg.solve(
            z.T @ z + 10 * np.eye(z.shape[1]), z.T @ (y - y.mean())
        )
    if y.min() == y.max():
        raise ValueError("constant training outcome")
    z, q = np.c_[np.ones(len(z)), z], np.c_[np.ones(len(q)), q]

    def objective(b):
        eta = z @ b
        grad = z.T @ (expit(eta) - y)
        grad[1:] += 10 * b[1:]
        return np.sum(np.logaddexp(0, eta) - eta * y) + 5 * b[1:] @ b[1:], grad

    opt = minimize(
        objective,
        np.zeros(z.shape[1]),
        method="L-BFGS-B",
        jac=True,
        options={"ftol": 1e-14, "maxiter": 2000, "gtol": 1e-8},
    )
    assert np.max(abs(opt.jac)) < 0.001
    return expit(q @ opt.x)


def mean_score(pred, y, binary):
    diff = abs(pred - y[:, None])
    return np.mean(diff**2 if binary else diff, axis=0)


def gains(s, binary):
    return s[:-1] - s[1:] if binary else 100 * (1 - s[1:] / s[:-1])


def fmt(v):
    return np.asarray(v, float).round(6).tolist()
