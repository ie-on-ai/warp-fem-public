# Hash records in this release

Each campaign from 03 on has a protocol (and, for some, the scripts) hashed with SHA-256 before the comparison runs. The record
files are `results/*/*.sha256`. They are unchanged, except those of campaigns 03 to 07: after the re-run of 2026-12-11 (`results/rerun-2026-12-11/`)
the line with the written date was removed from each of those five protocols, and each record now gives the new hash, the original hash and that
this was the only edit. To remove the absolute paths of the author's machine from the code, and to leave out campaign 10, eight
hashed scripts had to be edited. They no longer match their records. Everything else still matches.

Check with, for example: `awk 'NF>=2 && length($1)==64 {print $1"  "$2}' results/11/protocol.sha256 | sha256sum -c -`

| Campaign (record) | Result of the check on this release |
|---|---|
| 03, 04, 05, 06, 07 (protocol) | all match the renewed records (see above) |
| re-run of 2026-12-11 (`results/rerun-2026-12-11/protocol.sha256`) | matches; the record names the file by its path during the re-run, `results-rerun/protocol.md` |
| 08 (protocol, amendment A1), 09 (protocol, stretch), 11 (protocol and its 10 scripts), 12 (protocol and its 6 scripts), 13 (protocol) | all match |
| 11B (`protocol.sha256`, `amendment-A1.sha256`) | all match except `scripts/gci_mesh.py` (in both records) |
| 13 (`scripts.sha256`) | none of the 7 scripts match |

Every hashed protocol and amendment (all `*-protocol*.md` and `*amendment*.md` files named in a record) still matches its recorded hash (for 03 to 07, the renewed record).

Eight hashed scripts of campaigns 03 to 13 no longer match (campaigns 14, 15 and 16 are in their own sections at the end). This is accepted. In each of them only the path lines changed (plus one added line that defines the repository root from `__file__`, where a Python path needed it): a hard-coded absolute path to the
author's machine was replaced by a path computed from the script's own location (`sys.path.insert(0, ...)`, `cd ...`). No rule,
threshold or formula was changed. `scripts/gci_mesh.py` is the one exception to "only path lines": in addition, the block that read
campaign 10's stored results was removed, because campaign 10 is not part of this release. Since the re-run of 2026-12-11, `gci_mesh.py` and
`uq14_analyze.py` also read the 03 values at N = 24 and N = 32 from `results/03/first-run/` (those solves were not re-run; path lines only; the
tables they write are unchanged apart from the source-path strings of those two rows).

| File | SHA-256 recorded before the comparison | SHA-256 of the file in this release |
|---|---|---|
| `scripts/gci_mesh.py` | `755ca5e310da6cbb86e7a79fb2da3e7cfd291ac1f3608654db9c9e6e4c5269ee` | `ea02ab9e08b874337600899fded6535378a1113b7566c967b250775d37e55657` |
| `scripts/twin13_common.py` | `12132b087a033045ed7c3c7b4db0867e9595ef3429c1c2cbe35a4185668d8345` | `fc24e4fe3e48e438fcd7fbb3af74d7f4c366ca35d5324349f1edffb6a86819f4` |
| `scripts/twin13_strategies.py` | `c5833ffcb94a93ba068f7cfd2284a26b671efd6d44df4d7aeb4a5e148d31ec21` | `298216392e22b3a89eb8fe9758f151b143d4683cf791165d31655cbc4d53008a` |
| `scripts/twin13_truth.py` | `6314370303f9e3d4864c862bf03ea9db853f2845d55e6a68840ea781d44f1068` | `ab111267475fdb21ebd20a528d08da717b38c3b2772da7a84f9b7371f5e34864` |
| `scripts/twin13_verdict.py` | `e1bf155ee0d230c1a3702ce27a7c3bf1dc92c4dbc5c75ead60bec4b4fe240f27` | `fb758ae7cb5d674c4621f508187a691fb4d304de76c3653951eedcffdaf95628` |
| `scripts/twin13_zero_noise.py` | `b0dda0823f837c8b7cad7078f2cba11ecb605a2683b73abd789b01ef7605e366` | `a57d3f53bd0b887a0e17d85d5c7462a2118c36180eb40138d8ebc21430fe7b2d` |
| `scripts/twin13_zshift.py` | `b7a6dfe433c7c69c7883327925bb98f817b98a84d8d7b2db656129d55e632318` | `4707e794e3a3ad902f8f0f2e53a71afdd2f1f8c694703f9746972281bb52e523` |
| `scripts/twin13_run.sh` | `2c07df0458a20a1b4a8a51f1a0efec82fb8eed020267a5527624bd86c2557f38` | `87124be06de7070a3109b28dd0268057bd77096e6585c85b0596f7d6a342461a` |

## Campaign 14

Records: `results/14/protocol.sha256`, `protocol-A1.sha256`, `protocol-A2.sha256`, unchanged. Each holds the hash of its protocol text and the hashes of the
`scripts/uq14_*` files as they were at that time (the scripts were amended between the records, so the three records name different versions of
`uq14_analyze.py`, `uq14_chart.py`, `uq14_inputs.py`, `uq14_phase2.sh` and `uq14_plan.py`).

- The three protocol texts (`results/14-protocol.md`, `14-protocol-A1.md`, `14-protocol-A2.md`) are byte-identical to the originals and match their records.
- In the private source, the A2 record matched every script except `uq14_chart.py`, which was rewritten after the hash for presentation only; the
  report discloses this (section "Chart edit after the hash"). The older records matched only the scripts that had not changed since (protocol: 7 of 12, A1: 8 of 12).
- In this release, 11 of the 12 scripts were edited so that they find the repository from their own location (and, in `uq14_digitize.py`, so that the scratch
  directory comes from `UQ14_SCRATCH` or the system temporary directory; in `uq14_chart.py` the docstring no longer names a private virtual environment).
  Only those path and docstring lines changed; no rule, threshold or formula. `uq14_logic.py` is byte-identical and matches every record that names it.
  Result against the A2 record: 1 of 12 matches (`uq14_logic.py`). Of the 11 that fail, `uq14_chart.py` already failed in the private source (disclosed post-hash edit);
  the other 10 failed only because of the path edits. Since the re-run of 2026-12-11, `uq14_analyze.py` in the private source also differs
  from the A2 record, by its path lines only (it reads the 03 N = 24 values from `results/03/first-run/`); campaign 14's tables reproduce byte for byte.

| File | In the A2 record | Private source now | This release |
|---|---|---|---|
| `scripts/uq14_analyze.py` | `92a5edf85e80d6b4d766bd2f5b76e7e13821d47f612263763c407425f2f36187` | `125594b87ffe9259de920e628be6ef05cf6a326dd812bd5cd0e2e4738539bd71` | `3df215cba08a7df33737b472706243e7ae76cf8b75e5b858517e5c7c4bf796dd` |
| `scripts/uq14_chart.py` | `e99e534dfd3c66b434c21189482dbeac09e9c38c26c3dad66f12514191009de9` | `7eee90518fc4f8021750f408a2d96b3c96ecef41d3ebb1f8211754efb76e976e` | `ab89c839aabe3bbe0a2f2bbef604f1a7ac874ca2940f0a1575726b70e957a63c` |
| `scripts/uq14_cheng.py` | `4a7058bfa87346a7fbeec88492f6c4ee78d7c5347159ae57565e39a2718ab4b8` | `4a7058bfa87346a7fbeec88492f6c4ee78d7c5347159ae57565e39a2718ab4b8` | `fdcbd84db21dfec59112921ec25d52ab26e4608a6a026276f25494b601f9990f` |
| `scripts/uq14_digitize.py` | `1fddfc3063a1fbe1ef211b9a678a06f84a17970b30b9383bf333a19c9810987d` | `1fddfc3063a1fbe1ef211b9a678a06f84a17970b30b9383bf333a19c9810987d` | `780e0f1099effc51e90e9db7c28938f872e3be5571220b90ff190b13b5ab3d13` |
| `scripts/uq14_hu.py` | `134560374236971ae3dfaca119e022aaab426ac9ada7b31948d89259b8ac702b` | `134560374236971ae3dfaca119e022aaab426ac9ada7b31948d89259b8ac702b` | `61d8bff43be77709fea08864168b50886050986b178e5399ddfa73200a7c2a9f` |
| `scripts/uq14_inputs.py` | `a0329e9912adccabcacc1b73eb0143b77d89a21e02dc103e6f6fff9889f0db8a` | `a0329e9912adccabcacc1b73eb0143b77d89a21e02dc103e6f6fff9889f0db8a` | `4f9a8a525cca69fb22e3c4571a435c1836e985803594a2007e533eed658dcf9a` |
| `scripts/uq14_logic.py` | `4d15974fcdfb637d0ad8bed1a0e68d60355de7b3b7cf98ce7de850f2b08deae3` | `4d15974fcdfb637d0ad8bed1a0e68d60355de7b3b7cf98ce7de850f2b08deae3` | `4d15974fcdfb637d0ad8bed1a0e68d60355de7b3b7cf98ce7de850f2b08deae3` |
| `scripts/uq14_phase2.sh` | `ea98f2f8a5416764ce4d22ec9ab75de9417f011d73a625a9dac6fe7485042152` | `ea98f2f8a5416764ce4d22ec9ab75de9417f011d73a625a9dac6fe7485042152` | `fb17bc4054918247e9c0569941d4311ae86426da2124d635b4d1c065e5881220` |
| `scripts/uq14_plan.py` | `1cbd9ed2934a77a4d731c7cde3eb77e068a0f961f6d7d350d50a8cdbab455446` | `1cbd9ed2934a77a4d731c7cde3eb77e068a0f961f6d7d350d50a8cdbab455446` | `70ef23410aa3222373e6f0f290798f7ecd83653e237f655e644b73afc0949f2a` |
| `scripts/uq14_pool.py` | `abdd21ac3d4b5f249facd0e4d720cbebabe16edecae1b7518190ddf546665399` | `abdd21ac3d4b5f249facd0e4d720cbebabe16edecae1b7518190ddf546665399` | `bd58e8ef9f521580241832247fee41f1228470d915d20b83ffaf89e82b02e750` |
| `scripts/uq14_verify.py` | `85b9d3cfafb043b4835660beaff4ba1487e31da868eb161fae172396edda2ca7` | `85b9d3cfafb043b4835660beaff4ba1487e31da868eb161fae172396edda2ca7` | `d599a989596db0b73ee1c79b64b05c2435dbabd23c2901574391c45b34cb7ff8` |
| `scripts/uq14_worker.py` | `a249b7e8ba32275c5ec6c29923e7fc6f7812cabdb7aefffde7e539e4649817a7` | `a249b7e8ba32275c5ec6c29923e7fc6f7812cabdb7aefffde7e539e4649817a7` | `4ea08ae29f02494c4a2f4b02f665d3e72f8bfefe1563ea09c9abb3d1d63bf1f2` |

## Campaign 15 (parts 15A and 15C)

Records: `results/15A/protocol.sha256`, `results/15A/protocol-A1.sha256`, `results/15C/protocol.sha256`, `results/15C/protocol-A1.sha256`,
`results/15C/protocol-A2.sha256`, unchanged. Part 15B (campaign 10) is not in this release. The 15A records each hold the hash of the protocol text (the A1 record of
`results/15A-protocol-A1.md`) and the hashes of the 11 `scripts/uq15a_*` files; both 15A records name the same script hashes. The 15C protocol record holds the
hash of its text and of 10 scripts; the A1 record only the hash of the amendment text; the A2 record the hash of its text and of `uq15c_a2.py` and `uq15c_phase2.sh` (the
phase-2 driver was changed by A2, so the table uses the A2 record for these two and the protocol record for the other nine).

- The five protocol and amendment texts (`results/15A-protocol.md`, `15A-protocol-A1.md`, `results/15C-protocol.md`, `15C-protocol-A1.md`, `15C-protocol-A2.md`) are byte-identical to the originals and match their records.
- Private source now against the latest record: 15C, all 11 scripts match. 15A, 10 of 11 match; `scripts/uq15a_chart.py` does not (record `1db9f4f6…`, source now `d46dfbc1…`): it was edited after the hash.
  The 15A report discloses this edit (`results/15A-uncertainty-05.md`, section 3: "`uq15a_chart.py` was edited after the hash (the chart label for the failed plate runs; presentation only)", with the new hash prefix);
  the chart script only draws `viz/15A-intervals.png` from the stored results; the verdicts come from `uq15a_analyze.py` and `uq15a_logic.py`, which match their records.
- In this release, 9 of the 11 15A scripts and 6 of the 11 15C scripts were edited so that they find the repository from their own location (`_REPO`, shell scripts `cd "$(dirname "$0")/.."`),
  and in the two chart scripts the docstring no longer names a private virtual environment. Only those path and docstring lines changed; no rule, threshold or formula.
  Byte-identical to the private source and matching the latest record: `uq15a_inputs.py`, `uq15a_logic.py`, `uq15c_a2.py`, `uq15c_inputs.py`, `uq15c_model.py`, `uq15c_quant.py`, `uq15c_worker.py`.
  Of the edited scripts, the record check fails in this release for all of them (they match the record in the private source, except `uq15a_chart.py`, which already failed there).
- `results/15C/private/` and `results/15A/private/` are not published; 15C's `uq15c_analyze.py` and `uq15c_verify.py` read raw runs from there, so the 15C numbers cannot be rebuilt from this release. 15A's tables can (from `results/15A/runs/*.jsonl`).

### 15A

| File | In the latest record | Private source now | This release |
|---|---|---|---|
| `scripts/uq15a_analyze.py` | `18b796573e7a4cf9b3e74bb023e4d8ce8d99ad42b38ec8c92b8b56a6cac34e3a` | `18b796573e7a4cf9b3e74bb023e4d8ce8d99ad42b38ec8c92b8b56a6cac34e3a` | `3b74710fcd726cab0daba72e4c4f725bddcd6e74ede7479e592d66b8270f4c63` |
| `scripts/uq15a_chart.py` | `1db9f4f6025c24b2c33bdbcb6d62fde2c636156b63453f3332af7c94d2a983bf` | `d46dfbc1bbb63370a25019349642497fc0b59fbd8e97fb874beefcff4ca19686` | `ae33444b969e6e9364b87189323b07b738472d3a5f4db7cc6f3dd0718a812489` |
| `scripts/uq15a_chen.py` | `004c69693f479ce42c588d827f7074cd77d4425ecdaee975b4e8aca3eb33155f` | `004c69693f479ce42c588d827f7074cd77d4425ecdaee975b4e8aca3eb33155f` | `d1dad91c07d4547599e20179abc6703184d2c5cc2d2d716ee90f86ee21d5ffa0` |
| `scripts/uq15a_inputs.py` | `a666d43710adba910e33bd7fcbc2f0dcb0164c9594b61c7fc56b26ea1a8a1e6a` | `a666d43710adba910e33bd7fcbc2f0dcb0164c9594b61c7fc56b26ea1a8a1e6a` | `a666d43710adba910e33bd7fcbc2f0dcb0164c9594b61c7fc56b26ea1a8a1e6a` |
| `scripts/uq15a_logic.py` | `3427cbd44323eeee9cc46a3614acc2ba8aed3c44ddaefd34b796374803a9be61` | `3427cbd44323eeee9cc46a3614acc2ba8aed3c44ddaefd34b796374803a9be61` | `3427cbd44323eeee9cc46a3614acc2ba8aed3c44ddaefd34b796374803a9be61` |
| `scripts/uq15a_phase2.sh` | `ab157a742f36527d55ab60d9319cdb7154bb238023530c528667611077803e62` | `ab157a742f36527d55ab60d9319cdb7154bb238023530c528667611077803e62` | `45f6f537e5dcef9008e2ce9ad531b597c45bce9056d7e84df420a422331cb233` |
| `scripts/uq15a_plan.py` | `843cf1a203d40572d3c1e2bec53ee4616c442ae707546198c3d02bfe50ebd490` | `843cf1a203d40572d3c1e2bec53ee4616c442ae707546198c3d02bfe50ebd490` | `ba8dfce9cbbe90ed24ff11f1a1cd0b8c863ca88f1ae195c30507f85191d7d043` |
| `scripts/uq15a_plumb.py` | `70a670d2512ef0495b4ae71ec2541762486192ad55f6bac69b42bf2a0edcc20e` | `70a670d2512ef0495b4ae71ec2541762486192ad55f6bac69b42bf2a0edcc20e` | `4489e0dba30700541e842cf4cbf9ce45e6195e01021725daaa51116a06bbd0bf` |
| `scripts/uq15a_pool.py` | `0eebe09902a2f61fb49c6a9e04793f206b9a05317389a24036071ebb472d8a9b` | `0eebe09902a2f61fb49c6a9e04793f206b9a05317389a24036071ebb472d8a9b` | `bb4640859d850e6afd976ca7a6082b93c2e2e7ad359d44c851751150d31c0954` |
| `scripts/uq15a_verify.py` | `e4da3cd378a9af3dd67d05c999e4834bd1177a60bb42f9eb8c670ce68ab8ebbb` | `e4da3cd378a9af3dd67d05c999e4834bd1177a60bb42f9eb8c670ce68ab8ebbb` | `dbdd1a3402dabb8864355bb8bc054c27eeb3aa45e8cfcb02e4c4e4fa40b33c02` |
| `scripts/uq15a_worker.py` | `1e72538f72de77da3cbb6f12309016a77f6551692d045c9f3619ca10fb7bc04e` | `1e72538f72de77da3cbb6f12309016a77f6551692d045c9f3619ca10fb7bc04e` | `b7f378a69a2c94a9f6b274d7d94cefd42b0b1a3344538f1a23fbea3100ae8515` |

### 15C

| File | In the latest record | Private source now | This release |
|---|---|---|---|
| `scripts/uq15c_a2.py` | `f9a86edfeff21a0bf1cfd41521e74c4f6ee4587a8b2bfb76c93ddd3664705472` | `f9a86edfeff21a0bf1cfd41521e74c4f6ee4587a8b2bfb76c93ddd3664705472` | `f9a86edfeff21a0bf1cfd41521e74c4f6ee4587a8b2bfb76c93ddd3664705472` |
| `scripts/uq15c_analyze.py` | `33dba6730e4cec3dcfe08e6e8d7e286bbbf6387f050fdfe1e4df38f014ccddfd` | `33dba6730e4cec3dcfe08e6e8d7e286bbbf6387f050fdfe1e4df38f014ccddfd` | `4cf1aec2185aaa83558c19fb432ea7210160696336eacb548e2cff29819999f4` |
| `scripts/uq15c_chart.py` | `1962f5e71d40ad007574f94c944b2a193137d42fcf54f412bc24c9c2dd47bc46` | `1962f5e71d40ad007574f94c944b2a193137d42fcf54f412bc24c9c2dd47bc46` | `cde040952056bacbd6c014a50487824e17d041a0b4b8de95041b009f898a81cb` |
| `scripts/uq15c_inputs.py` | `7a8a4bf4c48d1afead903dba7d77185fc8677dca3d7114f64f166e24699686f4` | `7a8a4bf4c48d1afead903dba7d77185fc8677dca3d7114f64f166e24699686f4` | `7a8a4bf4c48d1afead903dba7d77185fc8677dca3d7114f64f166e24699686f4` |
| `scripts/uq15c_model.py` | `f8ecd0b82d4762b1d1b0118100ebef5c9082b56329cfac7abaa5e130f15b7eeb` | `f8ecd0b82d4762b1d1b0118100ebef5c9082b56329cfac7abaa5e130f15b7eeb` | `f8ecd0b82d4762b1d1b0118100ebef5c9082b56329cfac7abaa5e130f15b7eeb` |
| `scripts/uq15c_phase2.sh` | `50e1bfd0e1bf61481daaa6f794525fd4614e44e6635e4fc83761b2bdfcecf773` | `50e1bfd0e1bf61481daaa6f794525fd4614e44e6635e4fc83761b2bdfcecf773` | `12a1e0160c8f540acd10d6ea99b968233e43493b9e526511689eeae12716b26a` |
| `scripts/uq15c_plan.py` | `706894e515bf92adfa04cf9f89ecc390110b5fbbb81b5e32cd32ea25f4f4a241` | `706894e515bf92adfa04cf9f89ecc390110b5fbbb81b5e32cd32ea25f4f4a241` | `38de59a48271477d9021c2cce090a9d3ed019ce1edf71efcc5bbba359daa5d4e` |
| `scripts/uq15c_pool.py` | `062d8917a5d7ccd94941c90aa29392c5a208326d68c43fbbb7a002cdc99d8ca1` | `062d8917a5d7ccd94941c90aa29392c5a208326d68c43fbbb7a002cdc99d8ca1` | `c3eb01c8667e190a2c9185b6e855b993c5b9b2622b164b81975285bb3ad7e972` |
| `scripts/uq15c_quant.py` | `470cd6a96f09166b2cc8bb369fbbbfae4b50ccce8a39bf0d33b6505451036f06` | `470cd6a96f09166b2cc8bb369fbbbfae4b50ccce8a39bf0d33b6505451036f06` | `470cd6a96f09166b2cc8bb369fbbbfae4b50ccce8a39bf0d33b6505451036f06` |
| `scripts/uq15c_verify.py` | `4c1e0a6f3bf7bb0371745821daef11635e9f5ac5f07bfc5aba417144ef7ba934` | `4c1e0a6f3bf7bb0371745821daef11635e9f5ac5f07bfc5aba417144ef7ba934` | `6a2be75145aa76f6f4f91ec65a979663b3e4abe54caf51179a8590ab14b32b41` |
| `scripts/uq15c_worker.py` | `432325bf46aa0f14a6c6befec2b515af4920fb025969f085be50fc7fd6d2a9ef` | `432325bf46aa0f14a6c6befec2b515af4920fb025969f085be50fc7fd6d2a9ef` | `432325bf46aa0f14a6c6befec2b515af4920fb025969f085be50fc7fd6d2a9ef` |

## Campaign 16

Record: `results/16/protocol.sha256`, unchanged. It holds the hash of the protocol text and of the 10 `scripts/ve16_*` files as they were when it was written.

- The protocol text (`results/16-protocol.md`) is byte-identical to the original and matches the record.
- In the private source, 9 of the 10 scripts match the record. `scripts/ve16_chart.py` does not: it was edited after the hash, for the title of the trend panel only, and the report discloses this (section "Chart edit after the hash"; new hash begins `19490446`).
- In this release, 10 of the 10 scripts were edited so that they find the repository from their own location (`_REPO`, `cd "$(dirname "$0")/.."`), and in `ve16_chart.py` the docstring no longer names a private virtual environment. Only those path and docstring lines changed; no rule, threshold or formula. Byte-identical to the private source: none. Result against the record: 0 of 10 match in this release.
- `results/16/private/` (the paper and figure images) is not published. The derived tables are rebuilt from `results/16/runs/*.jsonl` by `scripts/ve16_analyze.py report`.

| File | In the record | Private source now | This release |
|---|---|---|---|
| `scripts/ve16_analyze.py` | `e72a7c0ab7fa25c83285fdb1c63dcd16caad0aa5c879af04c9e5725f1af0214e` | `e72a7c0ab7fa25c83285fdb1c63dcd16caad0aa5c879af04c9e5725f1af0214e` | `10723b1dc4def7e4c4f9e150ddcfd9e494a4e54872d0d994ba53609c41d54caa` |
| `scripts/ve16_chart.py` | `fa689ccd35d3cfbad23d884eea188d174680f99bf9adb73e1fbc0848e74c6055` | `19490446ff8fcce13617f7e56f46c716b94a41bcc0d676dc22f00a9be0229aab` | `c646f0c92a572d6442bc6b6299213b0c64d4c270203e3f8df2695938933389f2` |
| `scripts/ve16_cheng.py` | `aa74ce151f2a1782ee0d33656ae3b6dc7009750c52d1eb131d106cdfea186e35` | `aa74ce151f2a1782ee0d33656ae3b6dc7009750c52d1eb131d106cdfea186e35` | `324c18b349c3e523fff524e2d054d4c30dd0eb611a6faef7d5c747458b28c5fd` |
| `scripts/ve16_digitize.py` | `752da8c653ac2017acd537fba67d2dadbf7be072b140b02ba4321c80c7d8b20d` | `752da8c653ac2017acd537fba67d2dadbf7be072b140b02ba4321c80c7d8b20d` | `b2e83094248cb30d649c15b505c6ef52323713f522ec91ced089bb44e51b9365` |
| `scripts/ve16_inputs.py` | `fd10d4f74e755dec2977ee7c13ca43a6854f0a2da71e4ece853f1d05457a9f61` | `fd10d4f74e755dec2977ee7c13ca43a6854f0a2da71e4ece853f1d05457a9f61` | `5c051a9f75e79a9dc21f58fa0713b907b973c594fda5bef52a29949e105caf59` |
| `scripts/ve16_phase2.sh` | `7c922f9235cc88e6bc236fb1d30bd49e200f7f46dd5bce3824e49260a0a51317` | `7c922f9235cc88e6bc236fb1d30bd49e200f7f46dd5bce3824e49260a0a51317` | `ed369a340e345f7c7fed68a0a2ad12e49ecc48212f7cb7c8ded7ffb97007234e` |
| `scripts/ve16_plan.py` | `0ccdcd126abc265712ed30a07256725eb588d64dab486927de874ff043e280d3` | `0ccdcd126abc265712ed30a07256725eb588d64dab486927de874ff043e280d3` | `fa2580775da39482340f67e054c5f2566307c43389408b3a5d2ab0fd599321a0` |
| `scripts/ve16_pool.py` | `6271fc2ce344fef399d77fd12c26f8d5bade69fba1af8464730e4c06c01d9021` | `6271fc2ce344fef399d77fd12c26f8d5bade69fba1af8464730e4c06c01d9021` | `c738efb3d31bb32cd85233323ad4a83c3646fc07e32c963d9f46b7435ebb3ea2` |
| `scripts/ve16_verify.py` | `9a56152279ed2e30e24855a0753e2df5caf1181d1ac7cae77f60bb5106b4f7f5` | `9a56152279ed2e30e24855a0753e2df5caf1181d1ac7cae77f60bb5106b4f7f5` | `cc3d302d730fbbac1b9f333105e9a02ee68efacde4103951014987c6428eb195` |
| `scripts/ve16_worker.py` | `4b5eb8f8dc76f8587314df129c18986c874a642f4b7c004c85af6f9060956549` | `4b5eb8f8dc76f8587314df129c18986c874a642f4b7c004c85af6f9060956549` | `70ef69c8cfb21745edcf96e6b20fe369e35248ccc6d3d2dd040e5bfd1f32c8f5` |
