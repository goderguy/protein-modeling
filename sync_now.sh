#!/bin/bash
# Quick sync script - run this from Terminal.app to push changes to GitHub
# Usage: ./sync_now.sh "Optional commit message"

cd "$(dirname "$0")"

# Commit message
if [ -n "$1" ]; then
    MSG="$1"
else
    MSG="Auto-sync: $(date '+%Y-%m-%d %H:%M:%S')"
fi

echo "=== Protein Modeling GitHub Sync ==="
echo "Repository: $(pwd)"
echo "Commit message: $MSG"
echo ""

# Check for changes
CHANGES=$(git status --porcelain)
if [ -z "$CHANGES" ]; then
    echo "✓ No changes to sync."
    exit 0
fi

echo "Changes detected:"
echo "$CHANGES" | head -10
echo ""

# Stage, commit, push
git add -A
git commit -m "$MSG"

# Push with token
git push https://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@github.com/goderguy/protein-modeling.git main

if [ $? -eq 0 ]; then
    echo ""
    echo "✓ Successfully synced to GitHub!"
else
    echo ""
    echo "✗ Push failed. Try running manually:"
    echo "  git push origin main"
fi

