# Putting this folder on GitHub

1. Sign in at https://github.com and choose **New repository**. Name: `yellowfin-thesis-analysis`. Public or private; do **not** add a README, .gitignore or licence there (they are already in this folder).
2. Unzip this pack. Either
   - **Web upload:** open the new repository, choose **uploading an existing file**, drag in all files and folders from inside `yellowfin-thesis-analysis/` (including `.gitignore`), and commit; or
   - **Git (recommended):**
     ```bash
     cd yellowfin-thesis-analysis
     git init -b main
     git add .
     git commit -m "Thesis analysis code, documentation and figures"
     git remote add origin https://github.com/<user name>/yellowfin-thesis-analysis.git
     git push -u origin main
     ```
3. Updating an existing repository: copy the new files over your local clone, then `git add -A`, `git commit -m "Version 1.1.0: final run after data corrections"`, `git push`.
4. Before pushing, run `git status` and check that no data file (.xlsx other than Thesis_figure_list.xlsx, .pkl, .csv tables from Output_*, vessel_list.txt) is listed.
5. Put the repository address in the thesis (Appendix B and the README placeholders `[ADD: GitHub user name]`, also in `CITATION.cff`).
6. Optional: link the repository to Zenodo (https://zenodo.org, GitHub integration) and make a release to get a DOI you can cite in the thesis.
