"""Conditional flow matching of lagged, core-aligned C-alpha displacements on CPU."""
from dataclasses import dataclass
import numpy as np
from scipy.spatial.distance import cdist, pdist
from scipy.special import softmax


def rmsd(a, b):
    return np.sqrt(np.mean(np.sum((a - b) ** 2, axis=-1), axis=-1))


@dataclass
class Trajectory:
    key: str
    label: str
    condition: str
    xyz: np.ndarray
    ids: np.ndarray
    ns: np.ndarray
    pairs: np.ndarray


class DisplacementFlow:
    """Conditional mean velocity for a Gaussian-smoothed empirical CFM loss.

    Training examples are (starting pose, observed lagged displacement). In the
    training-only PCA basis we regress the velocity of straight independent
    endpoint interpolants using local Gaussian weights over the starting poses.
    The conditional expectation has a closed form, avoiding a neural optimizer.
    """
    rank = 4
    endpoint_sigma = 0.30  # Standardized displacement-PC units.
    ode_steps = 24

    def __init__(self, tracks):
        self.train_keys = {t.key for t in tracks}
        self.origins = np.concatenate([t.xyz[t.pairs[:, 0]] for t in tracks])
        ends = np.concatenate([t.xyz[t.pairs[:, 1]] for t in tracks])
        increments = (ends - self.origins).reshape(len(ends), -1)
        self.offset = increments.mean(axis=0)
        _, singular, axes = np.linalg.svd(increments-self.offset, full_matrices=False)
        self.axes = axes[:self.rank]
        self.scale = np.maximum(singular[:self.rank]/np.sqrt(len(ends)-1), 1e-6)
        self.centers = ((increments-self.offset) @ self.axes.T) / self.scale
        self.flat_origins = self.origins.reshape(len(ends), -1)
        distances = cdist(self.flat_origins, self.flat_origins)
        np.fill_diagonal(distances, np.inf)
        k = min(7, len(ends)-2)
        self.bandwidth = max(np.median(np.partition(distances, k, axis=1)[:, k]), 1e-6)

    def velocity(self, z, s, log_weight):
        # X_s=(1-s)Z+sY, Z~N(0,I), Y|i~N(center_i,sigma^2 I).
        # E[Y-Z | X_s=z, start] minimizes the squared-error CFM objective.
        variance = (1-s)**2 + (s*self.endpoint_sigma)**2
        weights = softmax(log_weight-cdist(z, s*self.centers, 'sqeuclidean')/(2*variance), axis=1)
        center = weights @ self.centers
        return center + ((s*self.endpoint_sigma**2 - (1-s))/variance) * (z-s*center)

    def advance(self, start, noise):
        flat = start.reshape(-1, self.flat_origins.shape[1])
        log_weight = -cdist(flat, self.flat_origins, 'sqeuclidean')/(2*self.bandwidth**2)
        z = noise.copy()
        step = 1/self.ode_steps
        for i in range(self.ode_steps):
            s = i*step
            velocity = self.velocity(z, s, log_weight)
            z += step*self.velocity(z+.5*step*velocity, s+.5*step, log_weight)
        delta = self.offset + (z*self.scale) @ self.axes
        return start + delta.reshape(len(z), *self.origins.shape[1:])


def energy_score(samples, truth):
    """Fair energy score in C-alpha RMS distance; excludes self-pairs."""
    spread = pdist(samples.reshape(len(samples), -1)).mean()/np.sqrt(truth.shape[0])
    return float(rmsd(samples, truth).mean() - .5*spread)
