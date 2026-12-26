This witness addresses the sufficient direction of Conjecture 4.2 of Li and Yuan (arXiv:2607.02239v1). The identifier `li-yuan-3.2` is an input label. The compressed JSON preserves the exact 109 coordinates. See `methods.md` for the search.

To read the artifact, base64-decode the data string and zlib-inflate it. Properties of
the decoded object, computed from it by code: n = 109; support = [1, 108] (one
representative of each of the two cosets C_1 and C_-1 = C_108); codeword of 109
entries, 62 ones and 47 twos, every entry nonzero (weight 109), entries summing to
0 mod 3; first ten entries [1, 2, 2, 2, 2, 1, 2, 2, 1, 1]; last ten entries
[1, 1, 1, 1, 1, 2, 1, 2, 1, 2]; sha256 of the decoded object re-serialized compactly
with sorted keys
a8d771dfb703bd981ab8d1e8668a434347dbe5afdd2f768d4bd17ec56d9bf66a.

The paper's Theorem 4.3 does not cover this code: its hypothesis must hold for every
nonempty union T of cosets inside the support, and for T = S = C_1 ∪ C_108 the
orthogonality condition (1) fails (T = −T) while the unique-representation condition
(2) fails because every nonzero ℓ mod 109 has either 13 or 14 unordered
representations ℓ = a + b with a, b ∈ S, so none is unique. The calculation is given in `methods.md`.

```json exact-claim
{
  "program": "cyclic-full-weight",
  "field": "F_3-cyclic-codes",
  "instance": "li-yuan-3.2",
  "value": 1,
  "claims": "new",
  "artifact": {
    "encoding": "zlib+base64",
    "data": "eNqrVspTsjI0sNRRKi4tKMgvKlGyijbUMTSwiNVRSs5PSS3PL0oBCxlBoSGUhEAEG8aCqTHEUIUQQ6g1RDIRxjJCk0EWQyeN0OwlFsLNj60FADRhNEk="
  }
}
```
