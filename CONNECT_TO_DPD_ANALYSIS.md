# Connect to Your Existing DPD_analysis Repository

## Step 1: Add Your GitHub Repository as Remote

You need to replace `YOUR_USERNAME` with your actual GitHub username.

### Option A: Using Terminal (Easiest)

Open terminal in Cursor and run:

```bash
cd /Users/tzortziskoulaxizis/Desktop/Stattgroup/Analysis

# Add your existing GitHub repository as remote
git remote add origin https://github.com/YOUR_USERNAME/DPD_analysis.git

# Verify it was added
git remote -v
```

**Replace `YOUR_USERNAME` with your GitHub username!**

### Option B: Using Cursor's Source Control Panel

1. Press `Ctrl+Shift+G` (or `Cmd+Shift+G` on Mac) to open Source Control
2. Click **...** (three dots menu)
3. Select **Remote** → **Add Remote**
4. Name: `origin`
5. URL: `https://github.com/YOUR_USERNAME/DPD_analysis.git`
6. Click **OK**

## Step 2: Make Your First Commit

### Using Terminal:

```bash
git commit -m "Initial commit: Computational physics analysis portfolio"
```

### Using Cursor Source Control:

1. Press `Ctrl+Shift+G`
2. Type commit message: `"Initial commit: Computational physics analysis portfolio"`
3. Click **✓ Commit**

## Step 3: Push to GitHub

### Important: Check if DPD_analysis repository has content

**If the repository is EMPTY (no commits):**

```bash
# Rename branch to main (GitHub's default)
git branch -M main

# Push to GitHub
git push -u origin main
```

**If the repository ALREADY HAS commits:**

```bash
# First, pull any existing content
git pull origin main --allow-unrelated-histories

# Then push
git push -u origin main
```

Or if the remote uses `master`:

```bash
git pull origin master --allow-unrelated-histories
git push -u origin master
```

### Using Cursor Source Control:

1. Click **...** → **Push** → **Push to...**
2. Select `origin` → `main` (or `master`)
3. Enter GitHub credentials when prompted

## Step 4: Authentication

When prompted for credentials:

- **Username**: Your GitHub username
- **Password**: Use a **Personal Access Token** (NOT your GitHub password)

### Get Personal Access Token:

1. Go to: https://github.com/settings/tokens
2. Click: **Generate new token (classic)**
3. Name: `Cursor Git Access`
4. Expiration: Choose your preference
5. Scopes: Check **`repo`** (full control)
6. Click: **Generate token**
7. **Copy the token** (you won't see it again!)
8. Use this token as your password when pushing

## Troubleshooting

### "Repository not found"
- Check your GitHub username is correct
- Verify the repository name is exactly `DPD_analysis`
- Make sure you have access to the repository

### "Updates were rejected"
- The repository has existing commits
- Use: `git pull origin main --allow-unrelated-histories` first
- Then push again

### "Remote origin already exists"
- Remove it first: `git remote remove origin`
- Then add again with the correct URL

## Verify Connection

After pushing, check:

```bash
git remote -v
```

Should show:
```
origin  https://github.com/YOUR_USERNAME/DPD_analysis.git (fetch)
origin  https://github.com/YOUR_USERNAME/DPD_analysis.git (push)
```

Visit your repository: `https://github.com/YOUR_USERNAME/DPD_analysis`

