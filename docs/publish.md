# Publish a repository update

Work in a Git clone and check that the remote points to a repository you maintain.

    git remote -v
    git status

Run the [reproduction checks](reproduce.md) before committing an update. If the solver package changes, verify the source manifest and keep the runtime monitor pinned to the matching digest. Keep the recorded publication outputs distinct from fresh runs.

After committing, push the branch to the authorized remote. For a version cited in a manuscript, create and push a new annotated tag. Use that tag for the manuscript's links and verify the setup guide and Numerical Supplement from a signed-out browser when the repository is public.

GitHub's [guide to pushing commits](https://docs.github.com/en/get-started/using-git/pushing-commits-to-a-remote-repository) describes remote setup and push commands.
