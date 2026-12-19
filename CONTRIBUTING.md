# Contributing

1. Open an issue before a larger change.
2. Work on a branch. Before a pull request run

       python -I tests/workflow/test_run.py
       python -I tests/check_public.py

   and, inside the research environment, `python workflow/run.py --dry-run` for the rules you changed.
3. Never commit data, participant identifiers, results tables or files over 1 MB; `tests/check_public.py`
   must print "OK".
4. Change software only through `containers/pixi.toml`; commit it together with the updated `containers/pixi.lock`.
5. Record analysis decisions (thresholds, exclusions, model choices) in `docs/decisions.md`.
