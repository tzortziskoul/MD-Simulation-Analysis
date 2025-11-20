#!/bin/bash
# Script to connect this repository to your existing DPD_analysis GitHub repository

echo "🔗 Connecting to GitHub repository DPD_analysis"
echo ""

# Check if remote already exists
if git remote get-url origin &>/dev/null; then
    echo "⚠️  Remote 'origin' already exists:"
    git remote -v
    echo ""
    read -p "Remove existing remote and add new one? (y/n): " remove_confirm
    if [ "$remove_confirm" = "y" ] || [ "$remove_confirm" = "Y" ]; then
        git remote remove origin
        echo "✅ Removed existing remote"
    else
        echo "❌ Cancelled"
        exit 1
    fi
fi

echo ""
read -p "Enter your GitHub username: " github_username

if [ -z "$github_username" ]; then
    echo "❌ Username cannot be empty"
    exit 1
fi

echo ""
echo "📝 Adding remote repository..."
git remote add origin https://github.com/${github_username}/DPD_analysis.git

echo ""
echo "✅ Remote added successfully!"
echo ""
echo "📋 Current remotes:"
git remote -v

echo ""
echo "📝 Next steps:"
echo "1. Make your first commit:"
echo "   git commit -m 'Initial commit: Computational physics analysis portfolio'"
echo ""
echo "2. Push to GitHub:"
echo "   git branch -M main"
echo "   git push -u origin main"
echo ""
echo "   (If repository already has commits, use: git pull origin main --allow-unrelated-histories first)"

