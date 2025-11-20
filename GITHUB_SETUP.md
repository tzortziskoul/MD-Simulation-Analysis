# GitHub Integration Guide for Cursor

This guide will help you connect Cursor with GitHub and manage your repositories.

## Step 1: Initialize Git Repository (if needed)

If you haven't initialized git in this directory yet:

```bash
cd /Users/tzortziskoulaxizis/Desktop/Stattgroup/Analysis
git init
```

## Step 2: Configure Git (if not already done)

Your git is already configured with:
- Name: Tzortzis Koulaxizis
- Email: tk16@illinois.edu

To change these if needed:
```bash
git config --global user.name "Your Name"
git config --global user.email "your.email@example.com"
```

## Step 3: Create GitHub Repository

### Option A: Using GitHub Website (Recommended for first time)

1. Go to https://github.com/new
2. Repository name: `computational-physics-analysis` (or your preferred name)
3. Description: "Computational physics and molecular dynamics analysis tools"
4. Choose **Public** (for portfolio) or **Private**
5. **DO NOT** initialize with README, .gitignore, or license (you already have these)
6. Click **Create repository**

### Option B: Using GitHub CLI (if installed)

```bash
gh repo create computational-physics-analysis --public --description "Computational physics and molecular dynamics analysis tools"
```

## Step 4: Connect Local Repository to GitHub

After creating the repository on GitHub, you'll see instructions. Run these commands:

```bash
cd /Users/tzortziskoulaxizis/Desktop/Stattgroup/Analysis

# Add all files
git add .

# Make your first commit
git commit -m "Initial commit: Computational physics analysis portfolio"

# Add GitHub remote (replace YOUR_USERNAME with your GitHub username)
git remote add origin https://github.com/YOUR_USERNAME/computational-physics-analysis.git

# Rename branch to main (GitHub's default)
git branch -M main

# Push to GitHub
git push -u origin main
```

## Step 5: Using Cursor's Built-in Git Features

### View Git Status
- Open the **Source Control** panel (Ctrl+Shift+G / Cmd+Shift+G)
- Or click the source control icon in the left sidebar

### Stage Files
- Click the **+** next to files you want to stage
- Or use **Stage All Changes** button

### Commit Changes
1. Type your commit message in the text box at the top
2. Click the **✓ Commit** button (or press Ctrl+Enter / Cmd+Enter)
3. Check **"Push to remote"** if you want to push immediately

### Push to GitHub
- Click the **...** menu in Source Control panel
- Select **Push** or **Push to...**
- Or use the sync button (circular arrows) if upstream is set

### Pull from GitHub
- Click **...** menu → **Pull**
- Or use the sync button

## Step 6: Making Changes and Updates

### Workflow:
1. **Make changes** to your code
2. **Stage files** (click + in Source Control panel)
3. **Commit** with a descriptive message
4. **Push** to GitHub

### Example Commit Messages:
- `"Add diffusion analysis script"`
- `"Fix Rg calculation for periodic boundaries"`
- `"Update documentation for order parameters"`
- `"Add GPU acceleration to MSD calculation"`

## Step 7: Authentication with GitHub

### If you get authentication errors:

**Option 1: Personal Access Token (Recommended)**
1. Go to GitHub → Settings → Developer settings → Personal access tokens → Tokens (classic)
2. Generate new token (classic)
3. Select scopes: `repo` (full control)
4. Copy the token
5. When pushing, use the token as your password

**Option 2: SSH Keys**
1. Generate SSH key: `ssh-keygen -t ed25519 -C "tk16@illinois.edu"`
2. Add to ssh-agent: `eval "$(ssh-agent -s)"` then `ssh-add ~/.ssh/id_ed25519`
3. Copy public key: `cat ~/.ssh/id_ed25519.pub`
4. Add to GitHub: Settings → SSH and GPG keys → New SSH key
5. Change remote URL: `git remote set-url origin git@github.com:USERNAME/REPO.git`

## Step 8: Cursor Git Integration Tips

### View Changes
- Click any file in Source Control to see diff
- Green = additions, Red = deletions

### Discard Changes
- Right-click file → **Discard Changes**

### Create Branches
- Click branch name (bottom left) → **Create new branch**
- Useful for trying new features without affecting main

### Merge Branches
- Switch to main branch
- Click **...** → **Branch** → **Merge Branch**

## Troubleshooting

### "Repository not found" error
- Check repository name and username are correct
- Verify you have access to the repository

### "Authentication failed"
- Use Personal Access Token instead of password
- Or set up SSH keys

### "Updates were rejected"
- Someone else pushed changes
- Pull first: `git pull origin main` then push again

### Large files won't upload
- GitHub has 100MB file limit
- Use Git LFS for large files: `git lfs install` then `git lfs track "*.gsd"`

## Quick Reference Commands

```bash
# Check status
git status

# Add all changes
git add .

# Commit
git commit -m "Your message"

# Push
git push

# Pull latest changes
git pull

# View commit history
git log

# Create new branch
git checkout -b feature-name

# Switch branches
git checkout main
```

## Next Steps

1. ✅ Initialize git repository
2. ✅ Create GitHub repository
3. ✅ Connect and push code
4. ✅ Make changes and commit regularly
5. ✅ Keep your portfolio updated!

Your code is now version-controlled and backed up on GitHub! 🎉

