#!/usr/bin/env bash
# Downloads the two public data files that the code reads. Run from the top folder of the repository:
#   bash code/download_public_data.sh
# 1. USMPD, the U.S. Monetary Policy Event-Study Database of Acosta, Ajello, Bauer, Loria and Miranda-Agrippino (2025),
#    from the Federal Reserve Bank of San Francisco.
# 2. The spreadsheet of Swanson (2021) with his announcement dates and his three estimated factors, from his website.
# The files are not part of this repository. USMPD is updated by its authors, so a later download can hold more
# announcements than the file behind the results here, which ends with the statement of 16 September 2026.
set -u
D="$(cd "$(dirname "$0")/.." && pwd)/data_public"
mkdir -p "$D/fed" "$D/swanson"
UA="Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7)"
curl -fsSL -A "$UA" -o "$D/fed/USMPD.xlsx" \
  "https://www.frbsf.org/wp-content/uploads/USMPD.xlsx" && echo "ok      USMPD" || echo "FAILED  USMPD"
curl -fsSL -A "$UA" -o "$D/swanson/pre-and-post-ZLB-factors-extended.xlsx" \
  "https://sites.socsci.uci.edu/~swanson2/papers/pre-and-post-ZLB-factors-extended.xlsx" && echo "ok      Swanson (2021)" || echo "FAILED  Swanson (2021)"
