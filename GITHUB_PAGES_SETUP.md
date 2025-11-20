# GitHub Pages Setup Guide

This guide will help you set up your GitHub Pages site to showcase your computational physics portfolio.

## Step 1: Initialize and Push to GitHub

1. **Initialize Git repository** (if not already done):
```bash
cd /Users/tzortziskoulaxizis/Desktop/Stattgroup/Analysis
git init
git add .
git commit -m "Initial commit: Computational physics analysis portfolio"
```

2. **Create a new repository on GitHub**:
   - Go to https://github.com/new
   - Name it something like `computational-physics-portfolio` or `molecular-dynamics-analysis`
   - Make it public (required for free GitHub Pages)
   - Don't initialize with README (you already have one)

3. **Connect and push**:
```bash
git remote add origin https://github.com/YOUR_USERNAME/YOUR_REPO_NAME.git
git branch -M main
git push -u origin main
```

## Step 2: Enable GitHub Pages

1. Go to your repository on GitHub
2. Click on **Settings** (top menu)
3. Scroll down to **Pages** in the left sidebar
4. Under **Source**, select:
   - **Branch**: `main`
   - **Folder**: `/ (root)`
5. Click **Save**

## Step 3: Access Your Site

Your site will be available at:
```
https://YOUR_USERNAME.github.io/YOUR_REPO_NAME/
```

It may take a few minutes to deploy. GitHub will show you the URL once it's ready.

## Step 4: Customize (Optional)

### Update GitHub Link in index.html

Edit `index.html` and replace:
```html
<a href="https://github.com/yourusername/Analysis" class="github-link">
```
with your actual GitHub username and repository name.

### Add Your Information

Update the README.md and index.html with:
- Your name
- Your institution/affiliation
- Your email (optional)
- Links to your other profiles (LinkedIn, ResearchGate, etc.)

## Step 5: Keep It Updated

Whenever you add new projects or update code:

```bash
git add .
git commit -m "Add new analysis project"
git push
```

GitHub Pages will automatically update your site!

## Alternative: Use a Custom Domain

If you have a custom domain:
1. Create a file named `CNAME` in your repository root
2. Add your domain name (e.g., `portfolio.yourname.com`)
3. Configure DNS settings with your domain provider

## Tips for Recruiters

- **Clear Project Organization**: Each folder has its own README explaining the project
- **Professional Presentation**: The GitHub Pages site provides a visual overview
- **Code Quality**: Well-documented scripts with clear purpose
- **Technical Skills**: Requirements.txt shows dependencies and technical stack

## Troubleshooting

- **Site not loading**: Wait 5-10 minutes after enabling Pages
- **Changes not showing**: Clear browser cache or wait a few minutes
- **404 errors**: Make sure `index.html` is in the root directory
- **Styling issues**: Check that all CSS is embedded in the HTML file

## Next Steps

Consider adding:
- More detailed project descriptions
- Example outputs/visualizations
- Links to published papers (if applicable)
- Contact information
- Resume/CV link

