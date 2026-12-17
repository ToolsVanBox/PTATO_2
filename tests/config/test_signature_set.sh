#!/usr/bin/env bash
# signature_set set in a run.config (not on the command line) reaches Dioscuri and the PostQC, with the set's floor.
# A closure in params reading params.signature_set itself saw the default ('blood') - fixed 2026-12-13.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); root=$(cd "$here/../.." && pwd)
tmp=${TMPDIR:-/tmp}; [ -d "$tmp" ] && [ -w "$tmp" ] || tmp=/tmp
w=$(mktemp -d "$tmp/signature_set.XXXXXX"); trap 'rm -rf "$w"' EXIT
fail=0
check() {   # set expected_names expected_floor ('' = none)
    printf "params {\n    signature_set = '%s'\n}\n" "$1" > "$w/run.config"
    out=$(cd "$w" && NXF_OFFLINE=true nextflow -q -c "$root/nextflow.config" -c "$w/run.config" run "$here/signature_args.nf" \
          --thresholds_ini "$root/assets/thresholds.ini" -profile local 2>&1)
    want_d="dioscuri: --signature-check PTA_schweigkofler,$2${3:+ --signature-floor $3}"
    if grep -qxF "postqc: --signature-names PTA_schweigkofler,$2" <<< "$out" && grep -qxF "$want_d" <<< "$out"; then
        echo "ok   $1"
    else echo "FAIL $1:"; echo "$out" | grep -E "^(postqc|dioscuri)|ERROR"; fail=1; fi
}
check blood SBS1,SBSblood,SBS5,SBS40,SBS19,SBS18,SBS9,SBS17a,SBS17b,SBS86,SBS87 0.04
check brain SBS1,SBS5,SBS8,SBS18,SBS39,SBS40,Temozolomide_Kucab 0.04
check generic SBS1,SBS5,SBS40,SBS18 ''
check SBS1,SBS5 SBS1,SBS5 ''
[ $fail -eq 0 ] && echo "all signature_set checks passed" || { echo "signature_set checks FAILED"; exit 1; }
