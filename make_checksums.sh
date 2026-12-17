#!/usr/bin/env bash
set -euo pipefail
sha256sum rt_validator.py rtk_validation.py rtk_real_data_t4_colab.py t4_selftest.py results/rtk_report.json docs/NOTE_TECHNIQUE.md > CHECKSUMS.sha256
cat CHECKSUMS.sha256
