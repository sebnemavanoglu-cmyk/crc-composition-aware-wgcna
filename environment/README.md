# Software environment

`requirements-r.txt` and `requirements-python.txt` record package names used in the archived analysis scripts. They are not version-pinned and are not substitutes for an `renv.lock` plus `pip`/Conda lockfile.

`bootstrap_renv.R` provides a controlled route to create the missing R lockfile. Before claiming a fully reproducible release, run the pipeline from downloaded public inputs in a clean environment, then add:

1. `renv.lock` created from the tested R environment;
2. a version-pinned Python lockfile;
3. a `sessionInfo.txt` / `pip freeze` report generated during that clean run; and
4. checksums for every downloaded and processed input.
