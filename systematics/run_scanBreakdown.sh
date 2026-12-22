#!/usr/bin/env bash
# =================================================================================================================== #
# Breakdown of the NoSC_f uncertainty into groups of nuisance parameters (buildDatacard.py GROUPS + Combine's automatic
# "autoMCStats" group): likelihood scans with the groups frozen cumulatively, then plot1DScan.py --breakdown, which
# subtracts the 68% widths in quadrature.
#
#   default groups "syst:autoMCStats":
#     main scan (from step 4)              everything floating                        -> total
#     freeze syst                          data stat. + MC stat. (+ NoSC_f_SB)
#     freeze syst,autoMCStats              data stat. only (NoSC_f_SB still floats: it is measured from the sideband data)
#   -> Syst = sqrt(total^2 - scan1^2), MC stat = sqrt(scan1^2 - scan2^2), Stat = scan2
#
# Every scan uses the same Asimov / snapshot, frozen parameters and ranges as step 4 (same options as
# run_expectedSensitivitySignificance.sh), so the frozen groups sit at their best-fit values.
#
# Outputs: higgsCombine.Breakdown<i>_NoSC_f_<f>.MultiDimFit.mH120.root (i = 1, 2, ...), Breakdown_NoSC_f_<f>.{pdf,png}
#
# usage: bash run_scanBreakdown.sh -m <main scan file> [-w workspace.root] [-f 0] [-G syst:autoMCStats] [-p 200]
#                                  [-z P1,P2] [-S K=V,...] [-x "ARGS"] [-R P=lo,hi:...]
# =================================================================================================================== #
set -e

NoSC_f="0"
WORKSPACE="workspace.root"
MAIN_SCAN=""
GROUPS_SEQ="syst:autoMCStats"
SCAN_POINTS="200"
NOSC_F_MIN="-1.0"     # same range as the main scan (run_expectedSensitivitySignificance.sh)
NOSC_F_MAX="1.5"
FREEZE=""
EXTRA_SET=""
EXTRA_ARGS=""
RANGES=""

usage() {
    echo "Usage: $0 -m MAIN_SCAN [-w PATH] [-f VALUE] [-G G1:G2:...] [-p N] [-z P1,P2] [-S K=V,...] [-x \"ARGS\"] [-R P=lo,hi:...]"
    echo "  -m, --main       Likelihood scan with everything floating (step 4: higgsCombine.ExpectedSensitivityScan_NoSC_f_<f>...)"
    echo "  -w, --workspace  Workspace (or step-8 snapshot file with -x) (Default: workspace.root)"
    echo "  -f, --nosc-f     NoSC_f of the Asimov dataset (Default: 0)"
    echo "  -G, --groups     Groups frozen cumulatively, colon-separated (Default: syst:autoMCStats)"
    echo "  -p, --points     Scan points per breakdown scan (Default: 200)"
    echo "  -z, --freeze     Parameters frozen at 0 in every scan, e.g. NoSC_f_SB (Default: none)"
    echo "  -S, --set        Extra --setParameters entries (Default: none)"
    echo "  -x, --extra      Extra combine arguments (Default: none)"
    echo "  -R, --ranges     --setParameterRanges entries; the NoSC_f entry is replaced by the scan range (Default: none)"
    exit 1
}

while [[ $# -gt 0 ]]; do
    case $1 in
        -m|--main)      MAIN_SCAN="$2";  shift 2 ;;
        -w|--workspace) WORKSPACE="$2";  shift 2 ;;
        -f|--nosc-f)    NoSC_f="$2";     shift 2 ;;
        -G|--groups)    GROUPS_SEQ="$2"; shift 2 ;;
        -p|--points)    SCAN_POINTS="$2"; shift 2 ;;
        -z|--freeze)    FREEZE="$2";     shift 2 ;;
        -S|--set)       EXTRA_SET="$2";  shift 2 ;;
        -x|--extra)     EXTRA_ARGS="$2"; shift 2 ;;
        -R|--ranges)    RANGES="$2";     shift 2 ;;
        -h|--help)      usage ;;
        *) echo "Unknown option: $1"; usage ;;
    esac
done

[ -f "${WORKSPACE}" ] || { echo "Error: Workspace file '${WORKSPACE}' not found!"; exit 1; }
[ -n "${MAIN_SCAN}" ] && [ -f "${MAIN_SCAN}" ] || { echo "Error: main scan '${MAIN_SCAN}' not found (run step 4 first)"; exit 1; }

FREEZE_LIST="r${FREEZE:+,${FREEZE}}"
FREEZE_SET=""
for p in ${FREEZE//,/ }; do FREEZE_SET="${FREEZE_SET},${p}=0"; done
SET_PARAMS="r=1,NoSC_f=${NoSC_f}${FREEZE_SET}${EXTRA_SET:+,${EXTRA_SET}}"
OTHER_RANGES=$(echo "${RANGES}" | tr ':' '\n' | grep -v '^NoSC_f=' | paste -sd: -)
SCAN_RANGES="NoSC_f=${NOSC_F_MIN},${NOSC_F_MAX}${OTHER_RANGES:+:${OTHER_RANGES}}"

# labels and colours of the breakdown components (plot1DScan.py: one label per scan, the last one is what stays floating)
label() {
    case $1 in
        syst)        echo "Syst" ;;
        autoMCStats) echo "MC stat" ;;
        sideband)    echo "NoSC_f_SB" ;;
        *)           echo "$1" ;;
    esac
}
COLORS=(2 4 8 6 7 9)

echo ""
echo "Target Workspace: ${WORKSPACE}"
echo "Main scan:        ${MAIN_SCAN}"
echo "Groups frozen cumulatively: ${GROUPS_SEQ//:/ -> }"
echo "Parameters: ${SET_PARAMS}   frozen: ${FREEZE_LIST}   ranges: ${SCAN_RANGES}   extra args: ${EXTRA_ARGS:-none}"
echo ""

FROZEN=""
OTHERS=()
LABELS=()
i=0
for g in ${GROUPS_SEQ//:/ }; do
    i=$((i + 1))
    FROZEN="${FROZEN:+${FROZEN},}${g}"
    OUT=".Breakdown${i}_NoSC_f_${NoSC_f}"
    echo "-------------------------------------------------------------------------"
    echo "Scan ${i}: frozen groups ${FROZEN}"
    echo ""
    combine -M MultiDimFit ${WORKSPACE} \
        -t -1 \
        --redefineSignalPOIs NoSC_f \
        --setParameters ${SET_PARAMS} \
        --freezeParameters ${FREEZE_LIST} ${EXTRA_ARGS} \
        --freezeNuisanceGroups ${FROZEN} \
        --algo grid --points ${SCAN_POINTS} --setParameterRanges ${SCAN_RANGES} \
        -n ${OUT}
    OTHERS+=("higgsCombine${OUT}.MultiDimFit.mH120.root:Freeze ${FROZEN//,/+}:${COLORS[$(( (i - 1) % ${#COLORS[@]} ))]}")
    LABELS+=("$(label ${g})")
    echo ""
done
LABELS+=("Stat")

BREAKDOWN=$(IFS=,; echo "${LABELS[*]}")
echo "-------------------------------------------------------------------------"
echo "plot1DScan.py --breakdown ${BREAKDOWN}"
echo ""
plot1DScan.py "${MAIN_SCAN}" --POI NoSC_f --main-label "Total" \
    --others "${OTHERS[@]}" --breakdown "${BREAKDOWN}" \
    -o Breakdown_NoSC_f_${NoSC_f}

echo ""
echo "=================================================================================="
echo "Outputs generated:"
for o in "${OTHERS[@]}"; do echo "  - ${o%%:*}"; done
echo "  - Breakdown_NoSC_f_${NoSC_f}.{pdf,png}"
echo "=================================================================================="
