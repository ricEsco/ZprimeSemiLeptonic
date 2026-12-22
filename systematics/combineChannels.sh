#!/usr/bin/env bash
# Combine single-bin datacards (e.g. SR and SB for muon and electron) into one multi-bin datacard, via Combine's own
# combineCards.py. No histogram merging is done here -- each card keeps its own bin, its own ROOT shapes file and its own
# flavor-specific nuisances; only identically-named nuisances (lumi, btag, pu, ttag, nnloQCD, ewk, muR/muF/isr/fsr/pdf,
# NoSC_f, NoSC_f_SB) are correlated across the bins.
#
# Every card is passed to combineCards.py as <bin>=<card>, with <bin> read from the card itself (e.g. UL18_muon_SR).
# This keeps the bin names in the combined card (combineCards.py would otherwise rename them ch1, ch2, ...), so the SR
# bins can be masked by name in the sideband-only fit: mask_UL18_muon_SR, mask_UL18_electron_SR.
#
# usage: bash combineChannels.sh [-o output.txt] <card1.txt> <card2.txt> [<card3.txt> ...]
#        default output: UL18_combined_datacard.txt next to the first card
set -euo pipefail

usage() {
    echo "usage: $0 [-o output.txt] <card1.txt> <card2.txt> [<card3.txt> ...]"
    exit 1
}

OUT=""
CARDS=()
while [[ $# -gt 0 ]]; do
    case $1 in
        -o|--output) OUT="$2"; shift 2 ;;
        -h|--help)   usage ;;
        *)           CARDS+=("$1"); shift ;;
    esac
done
[ ${#CARDS[@]} -ge 2 ] || usage
OUT="${OUT:-$(dirname "${CARDS[0]}")/UL18_combined_datacard.txt}"

# ---- <bin>=<card> arguments, bin names read from each card (first 'bin' line) ----------------------------------------
ARGS=()
BINS=()
for f in "${CARDS[@]}"; do
    [ -f "$f" ] || { echo "error: $f not found" >&2; exit 1; }
    b=$(awk '$1=="bin" {print $2; exit}' "$f")
    [ -n "$b" ] || { echo "error: no 'bin' line in $f" >&2; exit 1; }
    for seen in "${BINS[@]:-}"; do
        [ "$seen" != "$b" ] || { echo "error: bin $b appears twice (rebuild the cards with distinct --tag / channel)" >&2; exit 1; }
    done
    BINS+=("$b")
    ARGS+=("$b=$f")
done

combineCards.py "${ARGS[@]}" > "$OUT"
echo "wrote $OUT"
echo "bins: ${BINS[*]}"

echo
echo "-- bin/process/rate block (check: one column block per bin, same process list in each) --"
awk '/^bin /{n++} n==2{print} /^rate /{exit}' "$OUT"

echo
echo "-- flatParam declarations (expect NoSC_f and NoSC_f_SB once each; repeats from combineCards are harmless) --"
grep -n "flatParam" "$OUT" || echo "   none found (!)"

echo
echo "-- SR / SB bins (masks for the sideband-only fit: mask_<bin>) --"
for b in "${BINS[@]}"; do
    case $b in
        *_SR) echo "   $b   -> mask_$b" ;;
        *_SB) echo "   $b   (sideband)" ;;
        *)    echo "   $b   (no SR/SB tag)" ;;
    esac
done

echo
echo "-- common vs flavor-specific nuisance check --"
echo "   shared (should show a value in every bin column):"
grep -E "^(lumi_13TeV|xsec_ttbar|pu|btag_hf |ttag_corr|muR_ttbar|pdf|NoSC_f |NoSC_f_SB) " "$OUT" | head -n 8 || true
echo "   flavor-specific (should show a value only in the columns of one lepton, '-' in the others):"
grep -E "^(mu_id_stat|ele_id) " "$OUT" | head -n 2 || true
