# Publish on GitHub

The manuscript points to `https://github.com/jayant-nagpal/metric-graph-spectral-reproducibility`. Create an empty GitHub repository of that name under `jayant-nagpal`. Confirm the visibility and choose a license with your co-author if you want to grant reuse rights.

Open a terminal in the repository folder. If you received the ZIP, initialize Git and commit the files.

    git init -b main
    git add .
    git commit -m "Add metric-graph spectral reproduction package"

Connect the local repository and push the commit.

    git remote add origin https://github.com/jayant-nagpal/metric-graph-spectral-reproducibility.git
    git push -u origin main

Create and push the tag corresponding to the manuscript citation.

    git tag -a v1.0.0 -m "Paper reproduction package"
    git push origin v1.0.0

If the repository will be public, verify the URL from a signed-out browser. Download a copy and follow the quick-start guide to check the published files.
