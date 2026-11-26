# Audit: *Hecke Slopes, Frobenius Lifting, and Prime-Power Partition Congruences*

Draft audited: `manuscript/original/Hecke_Slopes_Submission_Revised.pdf` (19 pp.).
Rewrite: `manuscript/main.tex` → `manuscript/main.pdf` (13 pp.).

## 1. Summary

**Sections 2–6 of the draft are correct.** These are:
- the Frobenius lemma;
- the transfer theorem;
- the `U_p`-iterate formula;
- the slope regimes;
- the eta-power results;
- the `Δ` results.

Every displayed example was reproduced by the verification scripts.

**The critical-slope example (draft §§7–8) contains a substantive error.** The draft pairs `a(53) = 53(1−i)` with `χ(53) = +i`, but these values come from two incompatible embeddings of `Q(i)`.

- **Correct pairing.** In the embedding where `a(2) = −1−i` (hence `a(53) = 53(1−i)`), the Hecke relations force `χ(3) = χ(53) = −i`.
  - Using the q-expansion of the newform: `a(3) = −2+2i` and `a(9) = i`. The relation `a(9) = a(3)² − 9χ(3)` then gives `χ(3) = −i`.
  - Using the coefficient `a(53²) = −53² i`, computed directly from the draft's own product formula (Prop 8.1): it equals `a(53)² − χ(53)·53²` only if `χ(53) = −i`.
- **The local polynomial changes.** The correct normalized Hecke polynomial is `X² − (1−i)X − i = (X − 1)(X + i)`, not `X² − (1−i)X + i`. Its root ratio is `i`, of exact order 4.
- **Consequences:**
  - The Lucas sequence is `R_j = 1, 1−i, −i, 0`, periodic with period 4, and `R_j = 0` *exactly* (not merely mod 53) iff `j ≡ 3 (mod 4)`.
  - The draft's Theorem 7.1 (finite critical cycle) applies exactly, with `L = 4`. So the draft's Remark 7.2 ("not an exact characteristic-zero instance") is wrong.
  - Exact identities hold: `g|U_53^4 = 53^4 g` and `g|U_53^{4h−1} = 53^{4h} g|V_53`.
- **Direct confirmation.** The coefficient of `q^{53³}` in `qQ(q)` is `0` modulo `2³¹−1`. This matches `R_3 = 0`; the draft's recurrence predicts `−4·53³`.
- **Statements that are false as stated:**
  - The "period 18 / `j ≡ 17 (mod 18)`" claims (abstract, intro, Prop 7.3). The arithmetic of Prop 7.3 is right, but for the wrong recurrence.
  - The displayed congruence `p_34(53^17 n + 53^17 − 1) ≡ 0 (mod 53^18)`. It fails at `n = 0`, since `Re a(53^17) = 53^17` exactly.
  - Corollary 8.4. The true value is `v_53(p_35(53^17 − 1)) = 17`, not 18.
- **The rewrite replaces these with correct statements.** The method is unchanged and the results are stronger:
  - Thm 8.1: the exact period-4 cycle.
  - Eq. (8.1): `S_{53^{4h−1}} Q = 53^{4h} q^{52} Q(q^{53})`.
  - Thm 8.4: `p_A(53^{4h−1}n + 53^{4h−1} − 1) ≡ 0 (mod 53^{min(A−4h+2, 4h)})`, plus an exact descent and `v_53(p_A(53^{4h} − 1)) = 4h`.
  - First cases: `p_6(53³n + 53³ − 1) ≡ 0 (mod 53⁴)` and `v_53(p_7(53⁴ − 1)) = 4`.

**Product identity.** The product identity (Prop 8.1) is confirmed indirectly. The series `qQ*` is the real part of a Hecke eigenform; every Hecke relation was checked for `pn < 1500`. Its cusp orders and Robins sums are as stated.

**Prose and boxes.** The prose was rewritten for readability, and jargon was replaced (see §4). The rewrite has no boxed equations.

## 2. Verification

Run `python3 verification/run_all.py` (Python 3 + numpy; about 100 s). Logs go to `verification/logs/`.

| Script | Checks | What is verified |
|---|---:|---|
| `check_frobenius.py` | 4 | Lemma 2.1 (both signs) in 128 random cases, and its modulus is attained. Thm 2.2 in 256 random cases (all residues). Lemma 3.2 for six `(p, d, ν)`. |
| `check_local_dynamics.py` | 21 | Thm 3.1 closed form; the iterate identity on `Δ` (p = 5, 7), on `η²(τ)η²(11τ)` (p = 2, 3) and on `η(6τ)⁴` (p = 5, 11). Thm 4.1 bounds and Thms 4.3/4.4/4.5 over all `t ≤ 7` or `∞`, `s ≤ 12`, `χ = ±1`, `p ∈ {2,3,5}`. Real-form instances: `Δ` at small slope; level-11 form at p = 2, large slope; `a(p) = 0`. Thm 7.1 for root-of-unity ratios of order 2, 3, 4, 6. |
| `check_eta_powers.py` | 48 | Table 2 data. Prop 5.1 (`T_p`-annihilation) for all admissible `p < 60`, and its failure at non-admissible `p`. Thm 5.2 in 468 cases. The three displayed examples (`7⁴`, `5⁶`, `11¹²`) for k = 2, 3, 4, 7, with the exponent attained. Thm 5.3 descent and exact valuations for `h = 1, 2`. |
| `check_delta.py` | 13 | `v_p(τ(p)) = 1`. Thm 6.1 congruences (135 cases), descent and exact valuations. The examples `c_{k,125,101}(25n+24) ≡ 0 (mod 25)` and `v_5(c_{k,625,601}(24)) = 2` for `2 ≤ k ≤ 11`. |
| `check_level10.py` | 37 | Newform reconstructed from the product Q* with `a(2) = −1−i`: it is a Hecke eigenform with `χ(3) = −i`, and fails with `+i`. `a(53) = 53(1−i)`; the traces 106, −212; direct `a(53²) = −53² i`. Robins sums; cusp orders `1/10, 1/5, 1/2, {1,2}`; index 72; Sturm bound 18. The draft's Prop 7.3 arithmetic, as stated. The correct recurrence: period 4, exact zeros at `j ≡ 3 (mod 4)`, `a(53^j) = 53^j R_j`. `Re a(53^17) = 53^17` (valuation 17, refuting the draft's 18). Thm 8.4 mechanism at the first level. |
| `check_level10_deep.py` | 4 | Fast computation of Q* mod `2³¹−1` up to `q^{53³}`. `T(53²n) = 53² Im a(n)` for `n ≤ 52`, which matches the correct data and refutes the draft's prediction `3·53² Im a(n)`. `T(53³) = 0` (the draft predicts `−4·53³`). |

**Total: 127 checks, 0 failures.**

## 3. Mathematical review

1. **Error (draft §§7–8): character/embedding mismatch at 53.** Described in §1. The draft takes `a(2) = −1−i` from the LMFDB q-expansion and `χ(3) = i` from the LMFDB character page `χ_10(3,·)`. That character is the nebentypus of the conjugate form `ḡ`, for which `a(2) = −1+i`. Everything downstream of `χ(53)` changes:
   - draft Prop 7.3;
   - the final paragraph of §7;
   - Thm 8.3, its displayed example, and Cor 8.4;
   - the abstract and introduction, and the "periodic enhancement" narrative in §§9–10.

   The rewrite corrects all of these and adds Remark 8.2 with the direct numerical confirmations.
2. **Thm 4.1 proof.** The draft only asserts that `e_j` satisfies the recursive lower bound. The rewrite states and checks the needed inequalities `e_{j+1} ≤ min(t + e_j, s + e_{j−1})` and `s + e_{j−1} ≥ e_j`.
3. **Thm 4.5 proof.** The draft bounds the second term by `hs + t` without justification; that bound actually comes from the explicit valuation of `P_{2h−1}`. The rewrite says so.
4. **Lemma 2.1 proof.** The draft relies on "freshman's dream" and "telescope". The rewrite gives the chain of congruences and identifies the weakest modulus.
5. **Nebentypus of `η(dτ)^r`.** The draft leaves `χ` implicit; the rewrite states it as `(−4/·)` for odd `w`, trivial for even `w`. The verification confirms `λ_p = −χ(p)p^{w−1}` for every admissible `p < 60`.
6. **Thm 5.3 proof.** The auxiliary integer named `η` clashed with the eta function; it is now `m_0`. The rewrite records that `m_0 ≥ 0` is forced by the identity.
7. **Prop 8.1 `ε = 10` cusp order.** The draft gives the value "1 or 2". This is confirmed: 1 for `a ≡ ±1` and 2 for `a ≡ ±3 (mod 10)`.

### Points for the author
- **The LMFDB comparison through `q¹⁸` (Prop 8.1) was not redone online** (no network). The reconstructed eigenform does reproduce the quoted LMFDB data: `a(2)`, `Tr a(53)` and `Tr a(106)`. Please double-check which embedding the LMFDB lists with `χ_10(3,·)`.
- **References not verified:** the 2026 journal references (Banerjee–Kane, Boylan–Swati, O'Sullivan–Stone–Swati–Jin) and all page and volume data.
- **Original narrative.** If you prefer to keep a "residual period" example, the general mechanism (zeros of `R_j` mod `𝔭` along a progression) is still valid. However, it needs a form whose root ratio is *not* already a root of unity. The level-10 form at 53 is instead an exact-cycle example. The Further-questions paragraph now says this.

## 4. Presentation changes

- **New §2 "Notation"** defines everything up front:
  - `q`, `Z[[q]]`, `v_p`, `f`, `η`, the q-Pochhammer products, `c_{k,r1,r2}` and `B₂`;
  - `S_{M,b}`, `U_p` and `V_p`;
  - weight, level, nebentypus, normalized eigenform, good prime, `T_p`, coefficient field, CM and `Γ₀`/`Γ₁`;
  - `s, α, β, t`.
- **Jargon removed or explained:**
  - "transfer principle"/"source" → "eigenform", "the series `Q`";
  - "tropical Hecke divisibility" → "Guaranteed divisibility";
  - "two-state formula" → "Iterates of `U_p`";
  - "phase diagram" → "slope regimes";
  - "renormalization" → "rescaling";
  - "infinite-slope endpoint" → "the case `a(p) = 0`";
  - "freshman's dream" → an explicit statement;
  - "canonical coefficient" → "first coefficient in the progression".
- **Notation clashes resolved:**
  - the residues `β_j` vs `β = χ(p)p^s` → residues are now `b_j`;
  - the integer `η` in Thm 5.3 → `m_0`;
  - the product exponents `e_n` vs the guaranteed exponents `e_j` → `ε(n)`;
  - the trace series `T` vs the Hecke operator `T_p` → `g⁺`;
  - `P_A(q)` vs `P_j` → `𝒫_A(q)`;
  - the set `R` vs the sequence `R_j` → the set is listed explicitly.
- **Theorem 7.1 moved.** It now sits in §5 with the other slope results (Thm 5.3), since it is general.
- **Other:** no boxed equations; the pdflatex log is clean.

## 5. Draft → rewrite map

| Draft | Rewrite |
|---|---|
| §1 | §1 (applications updated for the correction) |
| — | §2 Notation (new) |
| §2: Lemma 2.1, Thm 2.2, Rem 2.3 | §3: Lemma 3.1, Thm 3.2, Rem 3.3 |
| §3: Thm 3.1, Lemma 3.2; §4: Thm 4.1, Thm 4.2 | §4: Thm 4.1, Lemma 4.2, Thm 4.3, Thm 4.4 |
| §4.1–4.4, Table 1; Thm 7.1 | §5: Thm 5.1 (small), 5.2 (critical), 5.3 (cycles; was 7.1), 5.4 (large), Table 1 |
| §5: Prop 5.1, Thm 5.2, Thm 5.3, Rem 5.4, Table 2 | §6: Prop 6.1, Thm 6.2, Thm 6.3, Rem 6.4, Table 2 |
| §6: Thm 6.1 | §7: Thm 7.1 |
| §7: Rem 7.2, Prop 7.3; §8: Prop 8.1, Rem 8.2, Thm 8.3, Cor 8.4 | §8: Thm 8.1 (corrected: exact period-4 cycle), Rem 8.2 (new: numerical confirmation), Prop 8.3 (= draft 8.1), Thm 8.4 (corrected; replaces Thm 8.3 and Cor 8.4) |
| §9, §10 | §9 (comparison and further questions merged) |
