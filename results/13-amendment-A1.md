# 13 amendment A1 (written 2026-11-29 after the hash and after the strategy runs started; changes no rule)

What happened: the planned pre-hash edits to `results/13-protocol.md` (final opening wording instead of "DRAFT written ...",
and the through-thickness shift in the limit paragraph) did **not** apply (a string match failed in my edit script), and the
hash and the strategy runs were started anyway because the commands were chained with `;` and not `&&`. The hashed
`results/13-protocol.md` (SHA-256 in `results/13/protocol.sha256`) therefore still carries the DRAFT opening line and the
statement "it is nested in z ... a stated limit" without the size of the z shift. Rules, criteria, truth, seeds, sigma and
the definition of "holds" are the ones the main session reviewed; they are unchanged. The hashed file is left untouched.
The strategy runs started at 11:54:13 (hash 11:54:13 KST; protocol file mtime 11:52:42), and their summary lines were printed in
the same command, so I saw the results before noticing the failed edit. The amendment changes no rule and no number.

Content that was meant to be in the protocol (model-only run `scripts/twin13_zshift.py`, `results/13/runs/zshift-n8-nz2.json`,
done before the hash): through-thickness shift, TV1 at the truth values, aligned N = 8, 2 Q2 elements per slab against 1:
W changes by +0.0010 um (25 C), +0.0006 um (100 C), +0.0008 um (150 C) (46.974261 against 46.973253; -2.661241 against
-2.661863; 30.962648 against 30.961843; peak 2.78 GB). About 1e-3 of the in-plane shift of -1.27 um: the missing
through-thickness independence is negligible for TV1 at N = 8. N = 16 with 2 per slab (about 15 GB) was not run.
Opening wording that was meant: "Protocol of campaign 13, 2026-11-29 KST. Its SHA-256 is the first line of
results/13/protocol.sha256 (UTC time last), with results/13/scripts.sha256. It is not changed after the first strategy run."
