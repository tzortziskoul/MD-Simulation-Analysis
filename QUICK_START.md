# 🚀 Quick Start: Connect Cursor to GitHub

## ✅ Step 1: Your Repository is Ready!

Your git repository is initialized and all files are staged. You're ready to connect to GitHub!

## 📋 Step 2: Create GitHub Repository

### Option A: Using GitHub Website (Easiest)

1. **Go to**: https://github.com/new
2. **Repository name**: `computational-physics-analysis` (or choose your own)
3. **Description**: "Computational physics and molecular dynamics analysis tools"
4. **Visibility**: Choose **Public** (for portfolio) or **Private**
5. **⚠️ IMPORTANT**: Do NOT check "Add a README file" - you already have one!
6. **Click**: "Create repository"

### Option B: Using GitHub CLI (if you have `gh` installed)

```bash
gh repo create computational-physics-analysis --public --description "Computational physics and molecular dynamics analysis tools"
```

## 🔗 Step 3: Connect and Push (Choose Your Method)

### Method 1: Using Terminal in Cursor

Open terminal in Cursor (`` Ctrl+` `` or `Cmd+` on Mac) and run:

```bash
cd /Users/tzortziskoulaxizis/Desktop/Stattgroup/Analysis

# Make your first commit
git commit -m "Initial commit: Computational physics analysis portfolio"

# Add GitHub remote (REPLACE YOUR_USERNAME with your actual GitHub username)
git remote add origin https://github.com/YOUR_USERNAME/computational-physics-analysis.git

# Rename branch to main (GitHub's default)
git branch -M main

# Push to GitHub
git push -u origin main
```

**When prompted for credentials:**
- **Username**: Your GitHub username
- **Password**: Use a **Personal Access Token** (not your GitHub password)
  - Get token: GitHub → Settings → Developer settings → Personal access tokens → Generate new token
  - Select scope: `repo`
  - Copy and use as password

### Method 2: Using Cursor's Source Control Panel

1. **Open Source Control**: Click the source control icon (left sidebar) or press `Ctrl+Shift+G` (`Cmd+Shift+G` on Mac)

2. **Make First Commit**:
   - You should see all your files listed
   - Type commit message: `"Initial commit: Computational physics analysis portfolio"`
   - Click **✓ Commit** button

3. **Add Remote**:
   - Click **...** (three dots) in Source Control panel
   - Select **Remote** → **Add Remote**
   - Name: `origin`
   - URL: `https://github.com/YOUR_USERNAME/computational-physics-analysis.git`

4. **Push**:
   - Click **...** → **Push** → **Push to...**
   - Select `origin` → `main`
   - Enter credentials when prompted

## ✏️ Step 4: Making Future Changes

### Workflow in Cursor:

1. **Edit your code** in Cursor
2. **Open Source Control** panel (`Ctrl+Shift+G`)
3. **Stage changes**: Click **+** next to files you changed
4. **Commit**: Type message and click **✓ Commit**
5. **Push**: Click sync button (circular arrows) or **...** → **Push**

### Quick Terminal Commands:

```bash
# Check what changed
git status

# Stage all changes
git add .

# Commit
git commit -m "Your descriptive message"

# Push
git push
```

## 🔐 Authentication Setup (One-Time)

### Personal Access Token (Recommended):

1. Go to: https://github.com/settings/tokens
2. Click: **Generate new token (classic)**
3. Name: `Cursor Git Access`
4. Expiration: Choose your preference
5. Scopes: Check **`repo`** (full control)
6. Click: **Generate token**
7. **Copy the token** (you won't see it again!)
8. Use this token as your password when pushing

### Or Use SSH (More Secure):

```bash
# Generate SSH key
ssh-keygen -t ed25519 -C "tk16@illinois.edu"

# Start ssh-agent
eval "$(ssh-agent -s)"

# Add key
ssh-add ~/.ssh/id_ed25519

# Copy public key
cat ~/.ssh/id_ed25519.pub

# Add to GitHub: Settings → SSH and GPG keys → New SSH key
# Then change remote URL:
git remote set-url origin git@github.com:YOUR_USERNAME/computational-physics-analysis.git
```

## 📊 View Your Repository

After pushing, visit:
```
https://github.com/YOUR_USERNAME/computational-physics-analysis
```

## 🎯 Common Tasks

### View Changes Before Committing:
- Click any file in Source Control panel to see diff
- Green = additions, Red = deletions

### Discard Changes:
- Right-click file → **Discard Changes**

### Create New Branch:
- Click branch name (bottom left) → **Create new branch**
- Useful for trying features without affecting main

### Pull Latest Changes:
- Click **...** → **Pull** (if working on multiple machines)

## 🆘 Troubleshooting

### "Repository not found"
- Check repository name and username are correct
- Make sure repository exists on GitHub

### "Authentication failed"
- Use Personal Access Token instead of password
- Or set up SSH keys

### "Updates were rejected"
- Someone else pushed changes
- Pull first: `git pull origin main` then push again

### "Large file" error
- GitHub has 100MB file limit
- Remove large files or use Git LFS

## ✅ You're All Set!

Your code is now:
- ✅ Version controlled locally
- ✅ Ready to push to GitHub
- ✅ Organized professionally
- ✅ Documented for recruiters

**Next**: Create your GitHub repository and push! 🚀

