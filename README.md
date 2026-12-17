# SCCI-RTK exploratoire : validation de la machinerie RT et test de covariance

**Statut : note de travail exploratoire (Draft / Scope-limited).** Hors noyau figé SCCI-CORE et hors EHK-SCCI-2026-V1.3. Aucune validation empirique de l'« équation de Ryu–Takayanagi–Kayad » n'est revendiquée.

## Résultats (exécutés sous Google Colab, reproductibles à l'identique)

| Test | Objet | Résultat |
|---|---|---|
| T1 | Géodésique minimale dans H² contre 2·arcsinh(ℓ/2ε) | PASS (erreur relative 1,18e-3 à N=100 ; 6,69e-5 à N=200) |
| T2 | Cohérence Brown–Henneaux, S = L/(4G) contre (c/3)·ln(ℓ/ε) | PASS (écart relatif 8,98e-4) |
| T3 | Invariance par reparamétrisation linéaire | PASS = défaut détecté : l'aire est invariante (1,2e-16), S_RTK codé est multiplié par abs(det J) (4,38378) |
| T4 | Confrontation à un S_surf externe indépendant | EN ATTENTE d'un jeu de données réel |

## Statut cohérent

- **RT standard** : machinerie validée sur AdS3/CFT2 (T1, T2).
- **Formule RTK telle que codée** (division par sqrt(abs(det g))) : réfutée sur le critère d'invariance (T3).
- **Validation empirique** : non établie (T4 en attente).
- L'enveloppe convexe utilisée est un substitut géométrique, pas une surface minimale.

## Contenu

- `rt_validator.py` : validateur (enveloppe convexe, métrique SPD constante, 2D/3D).
- `rtk_validation.py` : tests T1 à T3.
- `rtk_real_data_t4_colab.py` : test T4 (critère figé, provenance obligatoire).
- `t4_selftest.py` : auto-test de la logique de T4 (données générées, ne prouve rien sur la physique).
- `results/rtk_report.json` : rapport de l'exécution Colab.
- `docs/NOTE_TECHNIQUE.md` : note de travail.
- `data/s_surf_template.json` : format attendu pour T4 (valeurs à remplacer).
- `CHECKSUMS.sha256` : empreintes des fichiers.

## Exécution

```
pip install -r requirements.txt
python3 rtk_validation.py
```

T4 (uniquement avec un S_surf mesuré indépendamment du bulk, jamais généré à partir de A/(4G)) :

```python
from rtk_real_data_t4_colab import run_suite_with_t4, Criterion
crit = Criterion(rtol=1e-2, min_fraction=1.0, unit="nats")  # figer avant de lire les résultats
run_suite_with_t4("data/s_surf_dataset.json", crit, "results/rtk_t4_report.json")
```

## Citation

Voir `CITATION.cff`. Licence du code : MIT.

SHA-256 de l'archive `scci-rtk-exploratory-v0.1.0.zip` : `08ecf781e9ca5d909b16a0a61f742a1b6ec1bc5a244faef5c2de8de72e18d5c5`.

## Archive

Version 0.1.0 : https://doi.org/10.5281/zenodo.25314123 (DOI toutes versions : https://doi.org/10.5281/zenodo.25314122). Tag Git : `rtk-explore-v0.1.0`, commit `67596fe`.
