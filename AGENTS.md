# Instructions for any AI assistant or collaborator

1. Read PROJECT.md fully before changing anything.
2. Before editing, run `python update.py` and confirm every check passes.
3. After every pass (any change to code, results or conclusions):
   - edit the affected sections of PROJECT.md (status, open issues, next steps, pitfalls);
   - run `python update.py "one line on what changed and what was learned"`.
     It re-runs the checks, rewrites the results block, appends to the log and rebuilds the zip.
4. Never hand-edit the block between the AUTO markers.
5. A failing check is reported in PROJECT.md, never hidden or loosened without saying why.
6. Do not call anything novel until the literature search is done and recorded.
