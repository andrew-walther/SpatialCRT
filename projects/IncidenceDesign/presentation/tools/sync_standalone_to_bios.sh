#!/usr/bin/env bash
# ============================================================
# Script: sync_standalone_to_bios.sh
# Purpose: Mirror a standalone prelim part talk (Part I spillover or Part II incidence design)
#          from this repository into bios-dissertation/slides/prelim/part-1/ or part-2/, and
#          commit the mirrored sources there. Never pushes.
# Author: Andrew Walther
# Created: 2026-12-06
# Dependencies: bash, git, rsync
# ============================================================
#
# Usage:  sync_standalone_to_bios.sh spillover|incidence
#
# Normally run by the SpatialCRT post-commit hook
# (projects/IncidenceDesign/paper/thesis_chapter/tools/post_commit_hook.sh) when a commit touches
# a standalone talk, the shared theme, or the figures; safe to run by hand at any time.
#
#   spillover  projects/SpillSpatialDepSim/presentation/standalone/spillover_talk.qmd
#              -> bios-dissertation/slides/prelim/part-1/
#   incidence  projects/IncidenceDesign/presentation/standalone/incidence_design_talk.qmd
#              -> bios-dissertation/slides/prelim/part-2/
#
# The layout under part-N/ mirrors presentation/ so every relative path in the talk still works and
# the talk renders on its own:
#   standalone/<talk>.qmd, standalone/theme/   (exact mirror of the talk's own theme folder)
#   theme/                                     (exact mirror of the shared prelim theme)
#   figures/                                   (only the files the talk references, as an exact mirror)
# The rendered <talk>.html is copied for local viewing (bios-dissertation ignores *.html).
# part-N/README.md belongs to bios-dissertation and is never touched. The commit names only the
# mirrored paths ("Sync Part N standalone slides from SpatialCRT <sha>") and is made only when
# something changed. This copy is the standalone talk; the presented prelim deck is
# bios-dissertation/slides/prelim/draft/prelim_deck.qmd and is edited there.
#
# Environment:
#   BIOS_DISSERTATION  bios-dissertation checkout (default ~/GithubProjects/bios-dissertation).
# ============================================================
set -euo pipefail

fail() { echo "sync_standalone_to_bios: FAILED: $*" >&2; exit 1; }

case "${1:-}" in
  spillover) PROJECT="SpillSpatialDepSim"; STEM="spillover_talk"; PART="1" ;;
  incidence) PROJECT="IncidenceDesign"; STEM="incidence_design_talk"; PART="2" ;;
  *) fail "usage: $0 spillover|incidence" ;;
esac

TOOLS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPATIAL_ROOT="$(git -C "$TOOLS_DIR" rev-parse --show-toplevel)"
SHA="$(git -C "$SPATIAL_ROOT" rev-parse --short HEAD)"
SRC="$SPATIAL_ROOT/projects/$PROJECT/presentation"

# Inside a git hook GIT_DIR etc. point at SpatialCRT; clear them so each git call acts on its -C repo.
unset GIT_DIR GIT_WORK_TREE GIT_INDEX_FILE GIT_PREFIX GIT_OBJECT_DIRECTORY

BIOS="${BIOS_DISSERTATION:-$HOME/GithubProjects/bios-dissertation}"
TARGET_REL="slides/prelim/part-$PART"
TARGET="$BIOS/$TARGET_REL"

[ -d "$BIOS/.git" ] || [ -f "$BIOS/.git" ] || fail "not a git checkout: $BIOS"
[ -d "$TARGET" ] || fail "target directory missing: $TARGET"
for f in "standalone/$STEM.qmd" standalone/theme theme figures; do
  [ -e "$SRC/$f" ] || fail "missing input: $SRC/$f"
done

dirty="$(git -C "$SPATIAL_ROOT" status --porcelain -- "$SRC/standalone/$STEM.qmd" "$SRC/standalone/theme" "$SRC/theme" "$SRC/figures")"
if [ -n "$dirty" ]; then
  echo "sync_standalone_to_bios: WARNING: inputs have uncommitted changes; the copy is taken from the" >&2
  echo "  working tree, not exactly from $SHA:" >&2
  echo "$dirty" | sed 's/^/    /' >&2
fi

# Copy -----------------------------------------------------------------------------
mkdir -p "$TARGET/standalone" "$TARGET/figures"
cp "$SRC/standalone/$STEM.qmd" "$TARGET/standalone/"
rsync -a --delete "$SRC/standalone/theme/" "$TARGET/standalone/theme/"
rsync -a --delete "$SRC/theme/" "$TARGET/theme/"
# Only the figures the talk names (../figures/<file>), so the copy stays small.
LIST="$(mktemp)"
trap 'rm -f "$LIST"' EXIT
grep -o '\.\./figures/[^"'"'"' ),>]*' "$SRC/standalone/$STEM.qmd" | sed 's#^\.\./figures/##' | sort -u > "$LIST"
missing=0
while IFS= read -r f; do
  [ -e "$SRC/figures/$f" ] || { echo "sync_standalone_to_bios: WARNING: referenced figure missing: figures/$f" >&2; missing=$((missing+1)); }
done < "$LIST"
rsync -a --files-from="$LIST" "$SRC/figures/" "$TARGET/figures/" || [ $? -eq 23 ]  # 23: a listed file is missing (reported above)
# Drop files no longer referenced, so the figures folder stays an exact mirror of the referenced set.
( cd "$TARGET/figures" && find . -type f | sed 's#^\./##' | sort | comm -23 - "$LIST" | while IFS= read -r stray; do rm -f "$stray"; done )
[ ! -f "$SRC/standalone/$STEM.html" ] || cp "$SRC/standalone/$STEM.html" "$TARGET/standalone/$STEM.html"

# Commit the mirrored sources only ------------------------------------------------------
PATHS=("$TARGET_REL/standalone/$STEM.qmd" "$TARGET_REL/standalone/theme" "$TARGET_REL/theme" "$TARGET_REL/figures")
ignored="$(git -C "$BIOS" ls-files --others --ignored --exclude-standard -- "${PATHS[@]}")"
[ -z "$ignored" ] || fail "files are gitignored in bios-dissertation and would not be committed: $ignored"
git -C "$BIOS" add -A -- "${PATHS[@]}"

RESULT="no commit (nothing changed)"
if ! git -C "$BIOS" diff --cached --quiet -- "${PATHS[@]}"; then
  git -C "$BIOS" commit -q -m "Sync Part $PART standalone slides from SpatialCRT $SHA" -- "${PATHS[@]}"
  outside="$(git -C "$BIOS" show --name-only --format= HEAD | grep -v "^$TARGET_REL/" || true)"
  [ -z "$outside" ] || fail "commit $(git -C "$BIOS" rev-parse --short HEAD) touched paths outside $TARGET_REL: $outside"
  RESULT="bios-dissertation $(git -C "$BIOS" rev-parse --short HEAD)"
fi
n_fig="$(find "$TARGET/figures" -type f | wc -l | tr -d ' ')"
echo "sync_standalone_to_bios: OK: Part $PART standalone slides from SpatialCRT $SHA -> $RESULT; $n_fig figures ($missing referenced figure(s) missing)"
