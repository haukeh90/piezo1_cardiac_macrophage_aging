#!/bin/bash
# ==============================================================================
# Piezo1 | rerun of the figure scripts
#
# Copies the inputs of the selected steps from the original project folder (SRC)
# into RERUN, runs the scripts there (PIEZO_DIR=RERUN) and compares every table
# and figure written during the rerun with the original at the same path.
# Nothing is written to SRC.
#
#   SRC=/path/to/piezo_project RERUN=/path/to/piezo_rerun_check bash run_rerun.sh
#   STEPS="fig2de fig4de" ... bash run_rerun.sh       # selected steps only
#   RERUN_DRY=1 ... bash run_rerun.sh                # list what would run
#   RERUN_MARKERS=1 ... bash run_rerun.sh            # include the FindAllMarkers sections (Fig. 1c, 2b)
#   STEPS="de_age_wt_myeloid de_ko_12m_nuclei" ...   # not in the default list: pseudobulk DE (needs Libra);
#                                                    # also de_age_wt_cells, de_age_wt_nuclei, de_ko_2m_cells,
#                                                    # de_ko_2m_nuclei, de_ko_6m_cells, de_ko_12m_cells, fig2j
#   NAME_MAP=map.csv ... bash run_rerun.sh           # optional csv (original,repo): local input files or folders
#                                                    # named differently than in the scripts are renamed in the copy
# ==============================================================================
set -u
SRC="${SRC:-/path/to/piezo_project}"
RERUN="${RERUN:-/path/to/piezo_rerun_check}"
HERE="$(cd "$(dirname "$0")" && pwd)"
STEPS="${STEPS:-fig1bcd fig1efg fig2ab fig2de fig2f fig2gh fig4de}"

RSCRIPT="$(command -v Rscript || true)"
for c in /usr/local/bin/Rscript /opt/homebrew/bin/Rscript /Library/Frameworks/R.framework/Resources/bin/Rscript; do
  if [ -z "$RSCRIPT" ] && [ -x "$c" ]; then RSCRIPT="$c"; fi
done
[ -n "$RSCRIPT" ] || { echo "Rscript not found."; exit 1; }
[ -d "$SRC" ]     || { echo "Source folder not found: $SRC"; exit 1; }
case "$RERUN/" in "$SRC"/*) echo "RERUN must not be the source folder or lie inside it."; exit 1;; esac
LOG="$RERUN/_rerun_logs"; mkdir -p "$LOG" || exit 1
echo "Source: $SRC"; echo "Rerun : $RERUN"; echo "Steps : $STEPS"

copy_in() {  # relative file or folder, copied once
  rel="$1"
  if [ ! -e "$SRC/$rel" ]; then echo "   MISSING INPUT: $rel"; return; fi
  mkdir -p "$(dirname "$RERUN/$rel")"
  [ -e "$RERUN/$rel" ] || { echo "   copying $rel"; cp -R "$SRC/$rel" "$RERUN/$rel"; }
}
inputs_for() {
  case "$1" in
    fig1bcd|fig1efg|fig4de|de_age_wt_cells|de_age_wt_nuclei|de_ko_*) copy_in "data/piezo_harmony.rds" ;;
    fig2ab|fig2f|de_age_wt_myeloid) copy_in "final_macrophage_reclustering/data/Myeloid_final.rds" ;;
    fig2gh)  copy_in "final_macrophage_reclustering/data/Myeloid_final.rds"
             copy_in "final_macrophage_reclustering/tables/GO_term_summary_Channel_activty.xlsx" ;;
    fig2de)  copy_in "final_macrophage_reclustering/DEG_Age_WT/TLF/TLF_DEGs.csv"
             copy_in "final_macrophage_reclustering/DEG_Age_WT/MHCII/MHCII_DEGs.csv" ;;
    fig2j)   copy_in "data/hf_Myeloid.rds" ;;
  esac
}
echo; echo "== copying inputs"
for s in $STEPS; do inputs_for "$s"; done
if [ -n "${NAME_MAP:-}" ] && [ -f "$NAME_MAP" ]; then
  tail -n +2 "$NAME_MAP" | tr -d '\r' | while IFS=, read -r orig new; do
    orig="${orig%/}"; new="${new%/}"; [ -n "$orig" ] && [ -n "$new" ] || continue
    find "$RERUN" -depth -name "$orig" -not -path "$RERUN/_*" | while IFS= read -r f; do
      [ -e "$(dirname "$f")/$new" ] || { echo "   renaming $(basename "$f") -> $new"; mv "$f" "$(dirname "$f")/$new"; }
    done
  done
fi
sleep 1; touch "$LOG/.start"

printf 'step\tstatus\tminutes\n' > "$LOG/summary.tsv"
for s in $STEPS; do
  echo; echo "== step $s  ($(date '+%H:%M:%S'))"
  t0=$(date +%s)
  PIEZO_DIR="$RERUN" PIEZO_SRC="$SRC" RERUN_MARKERS="${RERUN_MARKERS:-}" "$RSCRIPT" "$HERE/run_step.R" "$s" > "$LOG/$s.log" 2>&1
  rc=$?; t1=$(date +%s)
  if [ $rc -eq 0 ]; then st="ok"; else st="FAILED"; fi
  printf '%s\t%s\t%s\n' "$s" "$st" "$(( (t1 - t0 + 30) / 60 ))" >> "$LOG/summary.tsv"
  echo "   $st"
  [ -f "$LOG/${s}_sections.tsv" ] && awk -F'\t' 'NR>1 && $3!="skipped" {printf "     %-10s %s%s\n", $3, $2, ($5!="" ? "  | " $5 : "")}' "$LOG/${s}_sections.tsv" | cut -c1-200
done

if [ -z "${RERUN_DRY:-}" ]; then
  echo; echo "== comparing tables and figures"
  PIEZO_DIR="$RERUN" PIEZO_SRC="$SRC" NAME_MAP="${NAME_MAP:-}" "$RSCRIPT" "$HERE/collect_and_compare.R" > "$LOG/collect_and_compare.log" 2>&1 \
    && sed -n '/===== table comparison/,$p' "$LOG/collect_and_compare.log" \
    || { echo "   collect_and_compare.R failed, see $LOG/collect_and_compare.log"; tail -n 5 "$LOG/collect_and_compare.log"; }
fi
echo; echo "== summary"; cat "$LOG/summary.tsv"; echo; echo "Logs: $LOG"; echo "Check: $RERUN/_panels_check"
