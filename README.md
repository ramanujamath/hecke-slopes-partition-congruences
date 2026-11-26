# Hecke slopes, Frobenius lifting, and prime-power partition congruences

Manuscript, audit and verification code for

> **Hecke Slopes, Frobenius Lifting, and Prime-Power Partition Congruences**
> Sumit Kumar Jha

The paper turns the action of `U_p` on a modular eigenform into congruences modulo powers of `p` for partition-type generating functions such as `f(q^k)^{p^A B} / f(q)^{p^A C − r}`.

- **The method.** A Frobenius lemma carries divisibility of extracted coefficients over to these series. How strong the result is depends on the slope `v_p(a(p))`.
- **The regimes.** Small, critical and large slope each have an explicit rescaling law, and `a(p) = 0` is the extreme case.
- **Applications:**
  - Serre's exceptional eta-powers `η^r` with `r = 4, 6, 8, 10, 14, 26`;
  - Ramanujan's `Δ` at 5 and 7;
  - a level-10 weight-3 newform that is critical at 53, whose `U_53`-iterates repeat exactly with period 4.

## Layout

```
manuscript/
  main.tex, sections/*.tex, references.tex   rewritten manuscript (amsart)
  main.pdf                                   compiled rewrite
  original/                                  the audited draft
verification/
  hslib.py                  exact and modular q-series, operators, Gaussian integers
  check_frobenius.py        Lemma 3.1, Thm 3.2, Lemma 4.2
  check_local_dynamics.py   Thms 4.1, 4.3, 5.1-5.4 on random data and real forms
  check_eta_powers.py       Section 6 (Prop 6.1, Thms 6.2, 6.3, examples)
  check_delta.py            Section 7
  check_level10.py          Section 8 (eigenform, character, Lucas sequence, product identity)
  check_level10_deep.py     direct check of a(53^3) up to q^(53^3) (about 1 minute)
  run_all.py                runs everything, writes logs/ and logs/SUMMARY.txt
AUDIT.md                    audit report
```

## Running the checks

```
cd verification
python3 run_all.py
```

This needs Python 3 and numpy. Current status: **127 checks, 0 failures**.

## Main audit finding

The draft's critical example at `p = 53` mixes two embeddings of `Q(i)`. With `a(53) = 53(1 − i)`, the correct value of the character is `χ(53) = −i`, not `+i`.

The normalized Hecke polynomial is then `(X − 1)(X + i)`. As a result:

- the `U_53`-iterates repeat exactly with period 4, not "period 18 modulo 53";
- the draft's displayed congruence `p_34(53^17 n + 53^17 − 1) ≡ 0 (mod 53^18)` and its Corollary 8.4 are false;
- the rewrite proves the corrected, stronger statements, e.g. `p_6(53³n + 53³ − 1) ≡ 0 (mod 53⁴)`.

See `AUDIT.md` for details.
