# palm_annot

## test_output/

`test_output/` holds the results of `test_script/run_test.bash` run against
`test_data/`. It is committed so that the effect of a change can be reviewed as
a diff, and the intent is that it always reflects the current state of the
source and binaries.

It is therefore always ok to overwrite `test_output/` without asking. After
changing anything that affects the pipeline, regenerate it:

```
cd test_script
bash run_test.bash      # not committed with execute permission
```

`bin/` and `py/` must be on `$PATH`.

Corollary: if `test_output/` disagrees with a fresh run, the committed files are
stale. Do not treat them as the expected result and do not debug towards them.
Regenerate, then review the diff.
