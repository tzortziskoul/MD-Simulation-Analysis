# 🎯 Using Git in Cursor - Visual Guide

## 📍 Current Status

✅ Git repository initialized  
✅ All files staged and ready  
✅ Ready for first commit and push to GitHub  

## 🖱️ Using Cursor's Source Control Panel

### Opening Source Control

**Keyboard Shortcut**: 
- Windows/Linux: `Ctrl + Shift + G`
- Mac: `Cmd + Shift + G`

**Or Click**: The source control icon in the left sidebar (looks like a branch/fork symbol)

### What You'll See

```
Source Control
├── 📝 MESSAGE (text box for commit message)
├── ✓ Commit (button)
├── ⚙️ ... (menu with more options)
└── Changes
    ├── 📄 Modified files (with + to stage)
    └── 📁 Untracked files (with + to stage)
```

## 🔄 Complete Workflow

### 1️⃣ Making Your First Commit & Push

**Step 1**: Open Source Control (`Ctrl+Shift+G`)

**Step 2**: You should see all your files listed. They're already staged!

**Step 3**: Type commit message:
```
Initial commit: Computational physics analysis portfolio
```

**Step 4**: Click **✓ Commit** button

**Step 5**: Add GitHub remote:
- Click **...** (three dots menu)
- Select **Remote** → **Add Remote**
- Name: `origin`
- URL: `https://github.com/YOUR_USERNAME/YOUR_REPO_NAME.git`

**Step 6**: Push to GitHub:
- Click **...** → **Push** → **Push to...**
- Select `origin` → `main` (or `master`)
- Enter GitHub credentials when prompted

### 2️⃣ Making Future Changes

**After editing code:**

1. **Open Source Control** (`Ctrl+Shift+G`)
2. **See your changes** listed under "Changes"
3. **Stage files**: Click **+** next to each file, or click **+** next to "Changes" to stage all
4. **Write commit message**: Be descriptive!
   - Good: `"Add GPU acceleration to MSD calculation"`
   - Bad: `"fix"` or `"update"`
5. **Commit**: Click **✓ Commit** button
6. **Push**: 
   - Click sync button (🔄 circular arrows) if upstream is set
   - Or **...** → **Push**

## 🎨 Visual Indicators

### File Status Icons

- **U** = Untracked (new file)
- **M** = Modified (changed file)
- **D** = Deleted
- **A** = Added (staged)
- **+** = Stage this file
- **-** = Unstage this file

### Color Coding

- **Green** = Additions in diff view
- **Red** = Deletions in diff view
- **Blue** = Modified lines

## ⌨️ Keyboard Shortcuts

| Action | Windows/Linux | Mac |
|--------|--------------|-----|
| Open Source Control | `Ctrl+Shift+G` | `Cmd+Shift+G` |
| Stage All | `Ctrl+K Ctrl+A` | `Cmd+K Cmd+A` |
| Commit | `Ctrl+Enter` (in message box) | `Cmd+Enter` |
| View Diff | Click file | Click file |
| Discard Changes | Right-click → Discard | Right-click → Discard |

## 🔍 Viewing Changes

### See What Changed

1. Click any file in Source Control panel
2. Diff view opens showing:
   - **Left**: Old version
   - **Right**: New version
   - **Green highlights**: Added lines
   - **Red highlights**: Deleted lines

### Compare Versions

- Right-click file → **Open Changes**
- Or click file in Source Control panel

## 🌿 Branch Management

### Create New Branch

1. Click branch name (bottom left, shows "master" or "main")
2. Click **Create new branch**
3. Enter branch name: `feature/new-analysis`
4. Start coding!

### Switch Branches

1. Click branch name (bottom left)
2. Select branch from list
3. Or use command: `git checkout branch-name`

### Merge Branch

1. Switch to `main` branch
2. Click **...** → **Branch** → **Merge Branch**
3. Select branch to merge

## 📤 Push & Pull

### Push (Upload to GitHub)

**Method 1**: Click sync button (🔄) if upstream is configured

**Method 2**: 
- Click **...** → **Push**
- Or **...** → **Push to...** → Select remote

### Pull (Download from GitHub)

- Click **...** → **Pull**
- Or sync button if configured

### Set Upstream

First time pushing:
- Click **...** → **Push** → **Set Upstream**
- Or use terminal: `git push -u origin main`

## 🛠️ Advanced Features

### Stash Changes (Temporary Save)

- Click **...** → **Stash** → **Stash Changes**
- Useful when you need to switch branches but aren't ready to commit

### View Commit History

- Click **...** → **View History**
- Or use terminal: `git log --oneline --graph`

### Revert Changes

- Right-click file → **Discard Changes**
- Or **...** → **Revert Changes**

## 💡 Pro Tips

1. **Commit Often**: Small, frequent commits are better than large ones
2. **Good Messages**: Write clear commit messages explaining *what* and *why*
3. **Review Before Commit**: Always check the diff before committing
4. **Pull Before Push**: Pull latest changes before pushing to avoid conflicts
5. **Use Branches**: Create branches for new features/experiments

## 🎯 Quick Reference

```
Daily Workflow:
1. Edit code
2. Ctrl+Shift+G (open Source Control)
3. Click + to stage files
4. Write commit message
5. Click ✓ Commit
6. Click sync button to push
```

## 🆘 Need Help?

- **Git not working?**: Check `git --version` in terminal
- **Authentication issues?**: See QUICK_START.md for token setup
- **Conflicts?**: Cursor will highlight conflicts - resolve manually
- **Lost changes?**: Check git reflog: `git reflog`

---

**You're ready to use Git in Cursor!** 🎉

Start with QUICK_START.md to connect to GitHub, then use this guide for daily workflow.

