#!/usr/bin/env bash
# Submit one Mol2 file to the SwissParam command-line interface and download
# the results archive. Follows https://www.swissparam.ch/command-line.php.
# Not called by run_all.sh; nothing in this repository depends on it.
# Usage: scripts/swissparam_submit.sh molecule.mol2 [mmff-based|match|both]
set -euo pipefail
MOL2=${1:?usage: $0 molecule.mol2 [approach]}
APPROACH=${2:-mmff-based}
URL=https://www.swissparam.ch:8443
curl -fsS "$URL/" >/dev/null
reply=$(curl -fsS -F "myMol2=@${MOL2}" "$URL/startparam?approach=${APPROACH}")
echo "$reply"
session=$(echo "$reply" | grep -oE 'Session number: [0-9]+' | grep -oE '[0-9]+')
[ -n "$session" ] || { echo "no session number in reply" >&2; exit 1; }
while true; do
  status=$(curl -fsS "$URL/checksession?sessionNumber=${session}")
  if echo "$status" | grep -q "Calculation is finished"; then break; fi
  if echo "$status" | grep -qiE "error|failed"; then echo "$status" >&2; exit 1; fi
  sleep 20
done
curl -fsS "$URL/retrievesession?sessionNumber=${session}" -o "$(basename "${MOL2%.mol2}")_swissparam.tar.gz"
echo "saved $(basename "${MOL2%.mol2}")_swissparam.tar.gz"
