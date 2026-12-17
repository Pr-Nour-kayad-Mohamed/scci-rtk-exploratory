
import csv, json, math, hashlib, platform, time
from dataclasses import dataclass, asdict
from pathlib import Path
import numpy as np
import scipy

from rt_validator import RyuTakayanagiKayadValidator


@dataclass(frozen=True)
class Criterion:
    """Critère d'accord, à figer AVANT de charger les données."""
    rtol: float = 1e-2
    min_fraction: float = 1.0        # part des échantillons devant être dans rtol
    unit: str = "nats"
    min_val: float = 0.0
    max_val: float = None


def file_sha256(path):
    h = hashlib.sha256()
    h.update(Path(path).read_bytes())
    return h.hexdigest()


def load_s_surf_dataset(filepath, crit):
    """Charge S_surf externe. Exige unité, provenance (source, method) et bornes."""
    path = Path(filepath)
    if not path.exists():
        raise FileNotFoundError(f"Fichier introuvable : {filepath}")
    suffix = path.suffix.lower()
    if suffix == ".json":
        payload = json.loads(path.read_text(encoding="utf-8"))
        if payload.get("unit") != crit.unit:
            raise ValueError(f"Unité : reçu {payload.get('unit')!r}, attendu {crit.unit!r}")
        for k in ("source", "method"):
            if not payload.get(k):
                raise ValueError(f"Provenance manquante : champ '{k}'")
        samples = payload.get("samples", [])
        meta = {"source": payload["source"], "method": payload["method"]}
    elif suffix == ".csv":
        samples, meta = [], {}
        with path.open(newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                if row.get("unit", crit.unit) != crit.unit:
                    raise ValueError(f"Unité incompatible : {row.get('unit')!r}")
                if not row.get("source"):
                    raise ValueError("Provenance manquante : colonne 'source'")
                meta["source"] = row["source"]
                item = {"id": row.get("id", f"row_{len(samples)}"),
                        "S_surf": float(row["S_surf"]),
                        "g_newton": float(row.get("g_newton", 1.0))}
                if row.get("positions_json"):
                    item["positions"] = json.loads(row["positions_json"])
                if row.get("g_matrix_json"):
                    item["g_matrix"] = json.loads(row["g_matrix_json"])
                samples.append(item)
    else:
        raise ValueError(f"Format non supporté : {path.suffix}")
    if not samples:
        raise ValueError("Aucun échantillon.")
    for i, s in enumerate(samples):
        if "S_surf" not in s:
            raise ValueError(f"Échantillon {i} sans S_surf")
        v = float(s["S_surf"])
        if not math.isfinite(v) or v < crit.min_val or (crit.max_val is not None and v > crit.max_val):
            raise ValueError(f"Échantillon {i} ({s.get('id')}): S_surf={v} hors bornes")
    return samples, meta


def plumbing_control(g_newton=1.0):
    """Contrôle de plomberie : S_surf := A/(4G) par construction (circulaire).
    Ne prouve RIEN sur la physique ; vérifie seulement que le code tourne."""
    v = RyuTakayanagiKayadValidator(g_newton=g_newton)
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]], float)
    g = np.eye(3)
    A, _ = v.hull_boundary_measure(pts, g)
    return [{"id": "synthetic_control_hull", "S_surf": A / (4 * g_newton),
             "positions": pts.tolist(), "g_matrix": g.tolist(),
             "g_newton": g_newton, "is_real_external_data": False}]


def t4_external_s_surf(samples, crit):
    results = []
    for s in samples:
        rec = {"id": s.get("id", "unknown"), "S_surf": s.get("S_surf"),
               "is_real_external_data": bool(s.get("is_real_external_data", True))}
        try:
            if "positions" not in s or "g_matrix" not in s:
                raise ValueError("'positions' et 'g_matrix' requis")
            v = RyuTakayanagiKayadValidator(g_newton=float(s.get("g_newton", 1.0)))
            rep = v.run_holographic_verification(
                np.asarray(s["positions"], float), np.asarray(s["g_matrix"], float),
                float(s["S_surf"]), rtol=crit.rtol)
            rec.update(rep)
        except ValueError as e:                  # échantillon invalide = échec compté
            rec.update({"ok": False, "error": str(e)})
        results.append(rec)

    n = len(results)
    n_ok = sum(1 for r in results if r["ok"])
    real = any(r["is_real_external_data"] for r in results)
    rels = [r["residu_relatif"] for r in results if "residu_relatif" in r]
    if not real:
        status = "PLUMBING_OK" if (n_ok == n and max(rels) < 1e-12) else "PLUMBING_BROKEN"
    else:
        status = "PASS" if n_ok / n >= crit.min_fraction else "FAIL"
    return {"status": status, "n_samples": n, "n_within_rtol": n_ok,
            "fraction": n_ok / n, "max_residu_relatif": max(rels) if rels else None,
            "samples": results}


def run_suite_with_t4(data_path=None, crit=None, out_json="rtk_t4_report.json"):
    crit = crit or Criterion()
    report = {"utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
              "criterion_predeclared": asdict(crit),
              "env": {"python": platform.python_version(),
                      "numpy": np.__version__, "scipy": scipy.__version__},
              "proxy": "enveloppe convexe (pas une surface minimale) ; teste S = A/(4G), "
                       "pas la formule RTK avec sqrt(det g) au dénominateur"}
    if data_path is None:
        samples = plumbing_control()
    else:
        raw, meta = load_s_surf_dataset(data_path, crit)
        samples = [dict(s, is_real_external_data=True) for s in raw]
        report["dataset"] = {"path": str(data_path), "sha256": file_sha256(data_path), **meta}
    report["t4_external_s_surf"] = t4_external_s_surf(samples, crit)
    Path(out_json).write_text(json.dumps(report, indent=2, default=str), encoding="utf-8")
    return report


if __name__ == "__main__":
    out = run_suite_with_t4()
    print(out["t4_external_s_surf"]["status"])
