#!/usr/bin/env bash
# =================================================================================================================== #
# Blinded Combine results from one datacard (steps 3-8 of README.md):
#   3) text2workspace --channel-masks -> workspace.root
#   8) fit to the unblinded sideband data, SR masked, NoSC_f frozen at 0  (run_sidebandFit.sh)
#   4) expected sensitivity scan + expected significance   (run_expectedSensitivitySignificance.sh)
#   5) likelihood-scan plot                                 (plot1DScan.py)
#   6) impacts                                              (run_impacts.sh)
#   7) pull study with toys                                 (run_fitDiagnostic_forPullTest.sh)
#   9) breakdown of the NoSC_f uncertainty: scans with nuisance groups frozen (run_scanBreakdown.sh; needs step 4)
#  10) goodness of fit of the SIGNAL REGION on DATA (run_signalRegionGoF.sh): first unblinding step. Never in the
#      default steps; needs SR templates built with --unblind --force-unblind-sr (checked before running)
#
# Modes of steps 4-7:
#   default         Asimov / toys from the pre-fit model
#   -r (realistic)  Asimov / toys from the step-8 snapshot: NoSC_f_SB and the nuisances at their sideband-data values
#                   (--snapshotName MultiDimFit --toysFrequentist --bypassFrequentistFit, SR masks set back to 0)
#   -z NoSC_f_SB    freeze NoSC_f_SB at 0 in every fit: option (a), only the gen-SR events are reweighted
# Use a separate workdir (-o) per mode: the output file names do not depend on the mode.
#
# The Combine settings live in the run_* scripts and are not changed here. Each step writes its full console output to
# logs/step<N>_<name>.log and a short summary to summaries/step<N>_<name>.txt; SUMMARY.txt collects all summaries.
#
# usage: bash runBlindedResults.sh -d <datacard> [-o <workdir>] [-s 3,4,5,6,7] [-f 0] [-r] [-z NoSC_f_SB] [-g 500]
# =================================================================================================================== #
set -o pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
HELPERS=(run_expectedSensitivitySignificance.sh run_impacts.sh run_fitDiagnostic_forPullTest.sh plot_FitDiagnostic_Pullplot.py
         run_sidebandFit.sh run_scanBreakdown.sh run_signalRegionGoF.sh)

DATACARD=""
WORKDIR=""
STEPS=""
NoSC_f="0"          # POI value for the Asimov dataset in steps 4-6
WORKSPACE="workspace.root"
REALISTIC=0         # 1: steps 4-7 from the step-8 sideband-data snapshot
FREEZE=""           # parameters frozen at 0 in steps 4-7 (NoSC_f_SB: option (a))
GOF_TOYS="0"        # step 8: toys for the saturated goodness of fit (0: skip)
SNAPSHOT_FILE="higgsCombine.SidebandFit.MultiDimFit.mH120.root"
BREAKDOWN_GROUPS="syst:autoMCStats"   # step 9: groups frozen cumulatively (buildDatacard.py GROUPS + autoMCStats)
SR_GOF_TOYS="500"                     # step 10: toys of the signal-region goodness of fit
SR_GOF_FREEZE_POI=0                   # step 10: 1 = NoSC_f fixed at 0 instead of floating

usage() {
    echo "Usage: $0 -d DATACARD [-o WORKDIR] [-s STEPS] [-f NoSC_f] [-r] [-z PARAMS] [-g N]"
    echo "  -d, --datacard   datacard written by buildDatacard.py / combineChannels.sh"
    echo "  -o, --workdir    where all Combine outputs go (default: the datacard's directory)"
    echo "  -s, --steps      comma-separated steps, run in the given order (default: 3,4,5,6,7; with -r: 3,8,4,5,6,7)"
    echo "  -f, --nosc-f     NoSC_f value of the Asimov dataset in steps 4-6 (default: 0)"
    echo "  -r, --realistic  steps 4-7 from the sideband-data snapshot of step 8 (realistic expected)"
    echo "  -z, --freeze     parameters frozen at 0 in steps 4-7, e.g. NoSC_f_SB for option (a) (default: none)"
    echo "  -g, --gof-toys   toys for the saturated goodness of fit in step 8 (default: 0 = skip)"
    echo "  -G, --groups     step 9: nuisance groups frozen cumulatively (default: syst:autoMCStats)"
    echo "      --sr-gof-toys N    step 10: toys of the signal-region goodness of fit (default: 500)"
    echo "      --sr-gof-freeze-poi  step 10: fix NoSC_f at 0 instead of letting it float"
    exit 1
}

while [[ $# -gt 0 ]]; do
    case $1 in
        -d|--datacard) DATACARD="$2"; shift 2 ;;
        -o|--workdir)  WORKDIR="$2";  shift 2 ;;
        -s|--steps)    STEPS="$2";    shift 2 ;;
        -f|--nosc-f)   NoSC_f="$2";   shift 2 ;;
        -r|--realistic) REALISTIC=1;  shift ;;
        -z|--freeze)   FREEZE="$2";   shift 2 ;;
        -g|--gof-toys) GOF_TOYS="$2"; shift 2 ;;
        -G|--groups)   BREAKDOWN_GROUPS="$2"; shift 2 ;;
        --sr-gof-toys) SR_GOF_TOYS="$2"; shift 2 ;;
        --sr-gof-freeze-poi) SR_GOF_FREEZE_POI=1; shift ;;
        -h|--help)     usage ;;
        *) echo "Unknown option: $1"; usage ;;
    esac
done

[ -n "${DATACARD}" ] || usage
if [ -z "${STEPS}" ]; then
    if [ ${REALISTIC} -eq 1 ]; then STEPS="3,8,4,5,6,7"; else STEPS="3,4,5,6,7"; fi
fi
[ -f "${DATACARD}" ] || { echo "Error: datacard '${DATACARD}' not found"; exit 1; }
DATACARD="$(cd "$(dirname "${DATACARD}")" && pwd)/$(basename "${DATACARD}")"
WORKDIR="${WORKDIR:-$(dirname "${DATACARD}")}"
mkdir -p "${WORKDIR}/logs" "${WORKDIR}/summaries"
WORKDIR="$(cd "${WORKDIR}" && pwd)"
LOGDIR="${WORKDIR}/logs"
SUMDIR="${WORKDIR}/summaries"

for tool in text2workspace.py combine combineTool.py plot1DScan.py plotImpacts.py; do
    command -v ${tool} > /dev/null || { echo "Error: ${tool} not found, run cmsenv in the Combine release first"; exit 1; }
done

# the run_* scripts expect to be called from the working directory (the pull script calls the plotter by relative path)
for h in "${HELPERS[@]}"; do cp -p "${SCRIPT_DIR}/${h}" "${WORKDIR}/"; done
cd "${WORKDIR}"


# -------------------------------------------------------------------------------------------------------------------- #
#                                                     Helpers                                                          #
# -------------------------------------------------------------------------------------------------------------------- #
duration() { printf "%dh%02dm%02ds" $(($1 / 3600)) $(($1 % 3600 / 60)) $(($1 % 60)); }

# run_step N NAME FUNCTION: full output to the log, stop on failure with the end of the log
run_step() {
    local n=$1 name=$2 func=$3
    local log="${LOGDIR}/step${n}_${name}.log"
    echo "[step ${n}] ${name}   (log: logs/step${n}_${name}.log)"
    local t0=$(date +%s)
    ( set -e; ${func} ) > "${log}" 2>&1
    local rc=$?
    STEP_TIME=$(duration $(( $(date +%s) - t0 )))
    if [ ${rc} -ne 0 ]; then
        echo "  FAILED (exit ${rc}) after ${STEP_TIME}. Last lines of the log:"
        tail -n 25 "${log}" | sed 's/^/    | /'
        exit ${rc}
    fi
    echo "  done in ${STEP_TIME}"
}

# summary file header + body from stdin; also echoed to the console
summarise() {
    local n=$1 name=$2 out="${SUMDIR}/step${n}_${name}.txt"
    { echo "=== Step ${n}: ${name}   ($(date '+%Y-%m-%d %H:%M'), ${STEP_TIME}) ==="; cat; echo ""; } > "${out}"
    sed 's/^/  /' "${out}"
    { echo "Blinded Combine results"
      echo "  datacard : ${DATACARD}"
      echo "  workdir  : ${WORKDIR}"
      echo "  NoSC_f   : ${NoSC_f} (Asimov dataset, steps 4-6)"
      echo "  mode     : ${MODE}"
      echo "  frozen   : r${FREEZE:+,${FREEZE}} (at 0: ${FREEZE:-none})"
      echo "  bins     : $(echo ${BINS})"
      echo "  ranges   : ${RANGES:-none} (unconstrained shapeU parameters)"
      echo ""
      cat "${SUMDIR}"/step*.txt; } > "${WORKDIR}/SUMMARY.txt"
}

require() { for f in "$@"; do [ -f "${f}" ] || { echo "Error: ${f} not found, run the earlier step first"; exit 1; }; done; }

# bins of the datacard (first 'bin' line) and the masks of its SR bins (<YEAR>_<lep>_SR, see buildCombineInput.py --tag)
BINS=$(awk '$1=="bin" {for (i = 2; i <= NF; i++) print $i; exit}' "${DATACARD}")
SR_MASKS=$(echo "${BINS}" | grep '_SR$' | sed 's/^/mask_/' | paste -sd, -)
SB_BINS=$(echo "${BINS}" | grep '_SB$' | paste -sd, -)
SB_MASKS=$(echo "${BINS}" | grep '_SB$' | sed 's/^/mask_/' | paste -sd, -)
CARD_GROUPS=$(awk '$2=="group" {print $1}' "${DATACARD}" | sort -u)

# unconstrained shape parameters (shapeU, see buildDatacard.py) are created with range [-1, 1]: widen to [-4, 4]
SHAPEU_PARAMS=$(awk '$2=="shapeU" {print $1}' "${DATACARD}" | sort -u)
RANGES=$(for p in ${SHAPEU_PARAMS}; do echo "${p}=-4,4"; done | paste -sd: -)
if awk '$2=="flatParam" && ($1=="NoSC_f" || $1=="NoSC_f_SB")' "${DATACARD}" | grep -q .; then
    echo "Warning: NoSC parameters declared 'flatParam' with 'shape' keep a unit-Gaussian constraint in Combine;"
    echo "         rebuild the datacard with the current buildDatacard.py (shapeU)."
fi

# arguments of the run_* scripts for steps 4, 6, 7: input workspace, frozen parameters, realistic-expected snapshot
FIT_WS="${WORKSPACE}"
RUN_ARGS=()
[ -n "${RANGES}" ] && RUN_ARGS+=(-R "${RANGES}")
[ -n "${FREEZE}" ] && RUN_ARGS+=(-z "${FREEZE}")
if [ ${REALISTIC} -eq 1 ]; then
    [ -n "${SR_MASKS}" ] && [ -n "${SB_BINS}" ] || { echo "Error: -r needs SR and SB bins in the datacard (found: ${BINS//$'\n'/ })"; exit 1; }
    FIT_WS="${SNAPSHOT_FILE}"
    RUN_ARGS+=(-S "$(echo "${SR_MASKS}" | sed 's/,/=0,/g; s/$/=0/')")
    RUN_ARGS+=(-x "--snapshotName MultiDimFit --toysFrequentist --bypassFrequentistFit")
fi
MODE="$([ ${REALISTIC} -eq 1 ] && echo "realistic expected (sideband-data snapshot)" || echo "pre-fit Asimov / toys")"

SCAN_FILE="higgsCombine.ExpectedSensitivityScan_NoSC_f_${NoSC_f}.MultiDimFit.mH120.root"
IMPACTS_NAME="Impacts_NoSC_f_${NoSC_f}"


# -------------------------------------------------------------------------------------------------------------------- #
#                                                      Steps                                                           #
# -------------------------------------------------------------------------------------------------------------------- #
step3() { text2workspace.py "${DATACARD}" --channel-masks --out="${WORKSPACE}"; }
step4() { bash run_expectedSensitivitySignificance.sh -w "${FIT_WS}" -f "${NoSC_f}" "${RUN_ARGS[@]}"; }
step5() { plot1DScan.py "${SCAN_FILE}" --POI NoSC_f -o "LikelihoodScan_NoSC_f_${NoSC_f}"; }
step6() { bash run_impacts.sh -w "${FIT_WS}" -f "${NoSC_f}" "${RUN_ARGS[@]}"; }
step7() { bash run_fitDiagnostic_forPullTest.sh -w "${FIT_WS}" "${RUN_ARGS[@]}"; }
step9() { bash run_scanBreakdown.sh -m "${SCAN_FILE}" -w "${FIT_WS}" -f "${NoSC_f}" -G "${BREAKDOWN_GROUPS}" "${RUN_ARGS[@]}"; }
step10() {
    local extra=()
    [ ${SR_GOF_FREEZE_POI} -eq 1 ] && extra+=(--freeze-poi)
    bash run_signalRegionGoF.sh -w "${WORKSPACE}" -g "${SR_GOF_TOYS}" ${SB_MASKS:+-e "${SB_MASKS}"} ${RANGES:+-R "${RANGES}"} "${extra[@]}"
}

# step 10 safety: every SR bin must have real data (buildCombineInput.py writes TNamed "blinded" into its ROOT file)
check_sr_unblinded() {
    python3 - "${DATACARD}" "$(dirname "${DATACARD}")" <<'PYEOF'
import os, sys, ROOT
card, base = sys.argv[1], sys.argv[2]
files = {}
for line in open(card):
    f = line.split()
    if len(f) >= 4 and f[0] == "shapes" and f[1] == "data_obs" and f[2].endswith("_SR"):
        files[f[2]] = f[3] if os.path.isabs(f[3]) else os.path.join(base, f[3])
if not files:
    sys.exit("no SR bins with a data_obs shapes line in %s" % card)
bad = []
for b, path in sorted(files.items()):
    rf = ROOT.TFile.Open(path)
    tag = rf.Get("blinded") if rf else None
    state = tag.GetTitle() if tag else "unknown"
    print("  %-20s data_obs: %s  (blinded: %s)" % (b, path, state))
    if not state.startswith("false"):
        bad.append(b)
if bad:
    sys.exit("SR data_obs of %s is not real data (sum of MC or unknown): rebuild these templates with "
             "buildCombineInput.py --tag SR --unblind --force-unblind-sr, then the datacards, then the workspace" % ", ".join(bad))
PYEOF
}

step8() { bash run_sidebandFit.sh -w "${WORKSPACE}" -m "${SR_MASKS}" -g "${GOF_TOYS}" ${RANGES:+-R "${RANGES}"}; }

echo "Datacard : ${DATACARD}"
echo "Workdir  : ${WORKDIR}"
echo "Steps    : ${STEPS}   (NoSC_f = ${NoSC_f})"
echo "Bins     : $(echo ${BINS})"
echo "Mode     : ${MODE}${FREEZE:+, frozen at 0: ${FREEZE}}"
echo ""
T_START=$(date +%s)

for n in ${STEPS//,/ }; do
    case ${n} in
        3)
            run_step 3 workspace step3
            {
                grep "^#" "${DATACARD}" | sed 's/^# */datacard: /'
                echo "processes : $(awk '$1=="process" && $2 !~ /^-?[0-9]+$/ {$1=""; print; exit}' "${DATACARD}")"
                echo "nuisances : $(awk '$2=="lnN"' "${DATACARD}" | wc -l) lnN, $(awk '$2=="shape"' "${DATACARD}" | wc -l) shape, $(awk '$2=="shapeU"' "${DATACARD}" | wc -l) shapeU (unconstrained: $(echo ${SHAPEU_PARAMS})), $(awk '$2=="flatParam"' "${DATACARD}" | wc -l) flatParam (+ autoMCStats)"
                echo "workspace : ${WORKDIR}/${WORKSPACE} ($(du -h "${WORKSPACE}" | cut -f1))"
                echo "warnings/errors in the log (count, message):"
                grep -iE "^(warning|error)" "${LOGDIR}/step3_workspace.log" | sort | uniq -c | sort -rn | head -n 10 || echo "  none"
            } | summarise 3 workspace
            ;;
        8)
            require "${WORKSPACE}"
            [ -n "${SR_MASKS}" ] && [ -n "${SB_BINS}" ] || { echo "Error: step 8 needs SR and SB bins in the datacard"; exit 1; }
            run_step 8 sideband_fit step8
            python3 "${SCRIPT_DIR}/summarizeCombineResults.py" sideband --log "${LOGDIR}/step8_sideband_fit.log" \
                --fitdiag fitDiagnostics.SidebandFit.root --gof-toys "${GOF_TOYS}" --out /dev/stdout \
                | { cat; [ "${GOF_TOYS}" -gt 0 ] && echo "GoF plot: $(ls GoF_sideband_saturated.* 2> /dev/null | tr '\n' ' ')"; true; } \
                | summarise 8 sideband_fit
            ;;
        9)
            require "${FIT_WS}" "${SCAN_FILE}"
            for g in ${BREAKDOWN_GROUPS//:/ }; do
                if [ "${g}" = "autoMCStats" ]; then
                    grep -q "autoMCStats" "${DATACARD}" || { echo "Error: no autoMCStats in the datacard"; exit 1; }
                else
                    echo "${CARD_GROUPS}" | grep -qx "${g}" || { echo "Error: group '${g}' not in the datacard (groups: $(echo ${CARD_GROUPS})); rebuild with the current buildDatacard.py"; exit 1; }
                fi
            done
            run_step 9 breakdown step9
            scans=(); frozen=(); comps=(); acc=""
            for g in ${BREAKDOWN_GROUPS//:/ }; do
                acc="${acc:+${acc}+}${g}"
                scans+=("higgsCombine.Breakdown$(( ${#scans[@]} + 1 ))_NoSC_f_${NoSC_f}.MultiDimFit.mH120.root")
                frozen+=("${acc}")
                case ${g} in syst) comps+=("Syst") ;; autoMCStats) comps+=("MC stat") ;; sideband) comps+=("NoSC_f_SB") ;; *) comps+=("${g}") ;; esac
            done
            comps+=("Stat")
            {
                python3 "${SCRIPT_DIR}/summarizeCombineResults.py" breakdown --main "${SCAN_FILE}" --scans "${scans[@]}" \
                    --frozen "${frozen[@]}" --components "${comps[@]}" --out /dev/stdout
                echo "plot: $(ls Breakdown_NoSC_f_${NoSC_f}.* 2> /dev/null | tr '\n' ' ')"
            } | summarise 9 breakdown
            ;;
        10)
            require "${WORKSPACE}"
            echo "[step 10] checking that the SR data are unblinded"
            check_sr_unblinded || exit 1
            run_step 10 sr_gof step10
            {
                python3 "${SCRIPT_DIR}/summarizeCombineResults.py" gof --data higgsCombine.SRGoF_data.GoodnessOfFit.mH120.root \
                    --toys "higgsCombine.SRGoF_toys.GoodnessOfFit.mH120.*.root" \
                    --evaluated "SR bins$([ ${SR_GOF_FREEZE_POI} -eq 1 ] && echo ', NoSC_f fixed at 0' || echo ', NoSC_f floating')" --out /dev/stdout
                echo "plot: $(ls GoF_SR_saturated.* 2> /dev/null | tr '\n' ' ')"
            } | summarise 10 sr_gof
            ;;
        4)
            require "${FIT_WS}"
            run_step 4 significance step4
            python3 "${SCRIPT_DIR}/summarizeCombineResults.py" significance --log "${LOGDIR}/step4_significance.log" --out /dev/stdout \
                | summarise 4 significance
            ;;
        5)
            require "${SCAN_FILE}"
            run_step 5 likelihood_scan step5
            {
                python3 "${SCRIPT_DIR}/summarizeCombineResults.py" scan --file "${SCAN_FILE}" --poi NoSC_f --at 0 1 --out /dev/stdout
                echo "plots: $(ls LikelihoodScan_NoSC_f_${NoSC_f}.* 2> /dev/null | tr '\n' ' ')"
            } | summarise 5 likelihood_scan
            ;;
        6)
            require "${FIT_WS}"
            run_step 6 impacts step6
            {
                python3 "${SCRIPT_DIR}/summarizeCombineResults.py" impacts --json "${IMPACTS_NAME}.json" --poi NoSC_f --top 20 --out /dev/stdout
                echo "plot: ${IMPACTS_NAME}.pdf"
            } | summarise 6 impacts
            ;;
        7)
            require "${FIT_WS}"
            run_step 7 pull_study step7
            python3 "${SCRIPT_DIR}/summarizeCombineResults.py" pulls --log "${LOGDIR}/step7_pull_study.log" --ntoys 1000 --out /dev/stdout \
                | summarise 7 pull_study
            ;;
        *)
            echo "Unknown step '${n}' (allowed: 3,4,5,6,7,8,9,10)"; exit 1 ;;
    esac
    echo ""
done

echo "All requested steps finished in $(duration $(( $(date +%s) - T_START ))). Summary: ${WORKDIR}/SUMMARY.txt"
