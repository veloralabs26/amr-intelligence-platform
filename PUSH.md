# Upload to GitHub

## 1. Create the repo
https://github.com/new → name it `amr-intelligence-platform`, Public.
**Do not** tick "Add a README" or a license — this folder already has both.

## 2. Upload
On the empty repo page click **"uploading an existing file"**, then drag in
*everything* from this folder — including the `model/`, `data/`, `docs/` and
`.github/` folders. Commit.

If the drag-and-drop misses `.github/` (some browsers hide dot-folders), create
it manually: **Add file → Create new file**, type
`.github/workflows/pages.yml` as the filename, and paste in the contents of
that file from this folder.

## 3. Turn on the live demo
Settings → Pages → Build and deployment → Source → **GitHub Actions**

Your demo goes live at:
https://veloralabs26.github.io/amr-intelligence-platform/

## 4. Fix the demo link in the README
README.md line 6 contains `REPLACE_ME`. Edit it on GitHub and change that URL to
the one above. One-line edit.

## 5. Put the Pages URL in your hackathon application
The "optional link to supporting material" field. You are claiming a working
MVP, so a reviewer will look for it.

---

`index.html` is the whole app — self-contained, no build step. That is why
GitHub Pages can serve it with no configuration beyond step 3.
