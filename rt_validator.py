
import math
import numpy as np
from scipy.spatial import ConvexHull
try:
    from scipy.spatial import QhullError
except ImportError:
    from scipy.spatial.qhull import QhullError


class RyuTakayanagiKayadValidator:
    def __init__(self, g_newton=1.0):
        if g_newton <= 0:
            raise ValueError("g_newton doit être > 0")
        self.g_newton = float(g_newton)

    @staticmethod
    def _check_metric(g, d):
        g = np.asarray(g, dtype=float)
        if g.shape != (d, d):
            raise ValueError(f"g doit être {d}x{d}, reçu {g.shape}")
        if not np.allclose(g, g.T, atol=1e-12):
            raise ValueError("g doit être symétrique")
        if np.linalg.eigvalsh(g).min() <= 0:
            raise ValueError("g doit être définie positive")
        return g

    def hull_boundary_measure(self, positions, g_matrix):
        P = np.asarray(positions, dtype=float)
        n, d = P.shape
        if d not in (2, 3):
            raise ValueError("d = 2 ou 3 uniquement")
        g = self._check_metric(g_matrix, d)
        try:
            hull = ConvexHull(P)
        except QhullError as e:
            raise ValueError(f"enveloppe dégénérée (points coplanaires ?) : {e}")
        total = 0.0
        for simplex in hull.simplices:
            V = P[simplex]
            E = V[1:] - V[0]
            gram = E @ g @ E.T
            total += math.sqrt(max(np.linalg.det(gram), 0.0)) / math.factorial(d - 1)
        return total, hull

    def bulk_volume(self, hull, g_matrix):
        d = hull.points.shape[1]
        g = self._check_metric(g_matrix, d)
        return math.sqrt(np.linalg.det(g)) * hull.volume

    def run_holographic_verification(self, positions, g_matrix, S_surf, rtol=1e-2):
        A, hull = self.hull_boundary_measure(positions, g_matrix)
        S_pred = A / (4.0 * self.g_newton)
        resid = abs(S_surf - S_pred)
        rel = resid / max(abs(S_surf), 1e-300)
        return {"area_gamma": A, "S_pred": S_pred, "residu": resid,
                "residu_relatif": rel, "ok": bool(rel <= rtol),
                "n_facettes": int(len(hull.simplices))}
