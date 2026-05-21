#!/usr/bin/env bash
# agentic-science skillpack installer.
#
# Copies the skills from this repository into a Claude Code project's
# .claude/skills/ directory so the skills are discoverable by name.
#
# Usage:
#   ./install.sh                    # install into ./.claude/skills/
#   ./install.sh ~/my-project       # install into ~/my-project/.claude/skills/
#   ./install.sh --global           # install into ~/.claude/skills/ (user-level)
#   ./install.sh --list             # list skills without installing
#   ./install.sh --only NAME[,NAME] # install only specific skills (comma-separated)
#   ./install.sh -h | --help        # show help

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SOURCE_SKILLS_DIR="$SCRIPT_DIR/skills"

if [[ ! -d "$SOURCE_SKILLS_DIR" ]]; then
  echo "Error: $SOURCE_SKILLS_DIR not found — run install.sh from the repo root." >&2
  exit 1
fi

usage() {
  sed -n '2,15p' "$0" | sed 's/^# \{0,1\}//'
  exit 0
}

list_skills() {
  echo "Available skills (39):"
  for d in "$SOURCE_SKILLS_DIR"/*/; do
    name="$(basename "$d")"
    [[ "$name" == "README.md" ]] && continue
    desc="$(awk -F': ' '/^short-description:/{print $2; exit}' "$d/SKILL.md" | tr -d '"')"
    printf "  %-42s %s\n" "$name" "${desc:0:80}"
  done
}

# Parse args
TARGET=""
ONLY=""
GLOBAL=false
LIST_ONLY=false

while [[ $# -gt 0 ]]; do
  case "$1" in
    -h|--help) usage ;;
    --list) LIST_ONLY=true; shift ;;
    --global) GLOBAL=true; shift ;;
    --only) ONLY="$2"; shift 2 ;;
    -*) echo "Unknown option: $1" >&2; usage ;;
    *) TARGET="$1"; shift ;;
  esac
done

if $LIST_ONLY; then
  list_skills
  exit 0
fi

# Resolve install target
if $GLOBAL; then
  INSTALL_ROOT="$HOME/.claude/skills"
else
  TARGET="${TARGET:-.}"
  INSTALL_ROOT="$TARGET/.claude/skills"
fi

mkdir -p "$INSTALL_ROOT"

# Determine which skills to install
SKILLS=()
if [[ -n "$ONLY" ]]; then
  IFS=',' read -ra SKILLS <<< "$ONLY"
else
  for d in "$SOURCE_SKILLS_DIR"/*/; do
    SKILLS+=("$(basename "$d")")
  done
fi

# Copy skills
INSTALLED=0
SKIPPED=0
for skill in "${SKILLS[@]}"; do
  src="$SOURCE_SKILLS_DIR/$skill"
  if [[ ! -d "$src" ]]; then
    echo "  skip $skill (not found in repo)"
    SKIPPED=$((SKIPPED + 1))
    continue
  fi
  dst="$INSTALL_ROOT/$skill"
  if [[ -d "$dst" ]]; then
    echo "  overwrite $skill"
    rm -rf "$dst"
  else
    echo "  install  $skill"
  fi
  cp -R "$src" "$dst"
  INSTALLED=$((INSTALLED + 1))
done

echo ""
echo "OK installed $INSTALLED skills into $INSTALL_ROOT"
if [[ $SKIPPED -gt 0 ]]; then
  echo "   ($SKIPPED skipped)"
fi
echo ""
echo "Next steps:"
echo "  1. Open Claude Code in this directory (or restart if already open):"
echo "       claude"
echo "  2. Verify a skill is loadable, e.g.:"
echo "       > Use the scrnaseq-scanpy-core-analysis skill to QC my data"
