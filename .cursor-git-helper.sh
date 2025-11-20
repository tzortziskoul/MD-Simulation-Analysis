#!/bin/bash
# Quick Git Helper Script for Cursor
# This script helps you quickly commit and push changes

echo "🔍 Checking git status..."
git status --short

echo ""
echo "📝 Files ready to commit:"
git diff --cached --name-only 2>/dev/null || echo "No files staged"

echo ""
read -p "Enter commit message (or press Enter to skip): " commit_msg

if [ -z "$commit_msg" ]; then
    echo "❌ No commit message provided. Exiting."
    exit 1
fi

echo ""
echo "💾 Committing changes..."
git commit -m "$commit_msg"

echo ""
read -p "Push to GitHub? (y/n): " push_confirm

if [ "$push_confirm" = "y" ] || [ "$push_confirm" = "Y" ]; then
    echo "🚀 Pushing to GitHub..."
    git push
    echo "✅ Done!"
else
    echo "⏸️  Commit created. Push manually with: git push"
fi

