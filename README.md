
# Ramsey verification

Exact rational checks for bounds in adaptive clique queries. The scripts
verify inequalities for small clique sizes, recursive profiles, and
query-budget intervals.

Use Python 3.8 or later. The scripts use only the standard library.

    python run_all.py

Use `python run_all.py quick` to skip the two longest profile checks.
Results are written to `output/`. The runner exits with a nonzero status
if any check fails.
