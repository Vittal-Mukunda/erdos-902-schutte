# Unpublished notes on f(5) (Erdős Problem #902)

Vittal Mukunda, 5 December 2026

These notes are not in my manuscript. All proofs and computations here were produced and checked with Claude (an AI
model). No human expert has reviewed them, so please treat them as unrefereed.

**Notation.** T is a tournament on N players. D(X) is the set of players who beat every member of X. d⁻(v) is the
number of players who beat v. **P_k** means every triple has at least k common winners. S_5 means every 5-set has a
common winner. C(a, b) is a binomial coefficient.

## 1. The general form of your 122-player result

**Theorem A.** If k ≥ 3, every tournament with P_k has at least 8k + 11 players.

- k = 5 gives 51 (the f(4) ≥ 51 argument in my paper).
- k = 14 gives 123. This is your statement that every 122-player tournament has a triple with at most 13 common winners.
- The same bound 8k + 11 also holds for k = 1 and k = 2, and it is exact there: 19 (Paley tournament on 19 players)
  and 27 (Paley tournament on GF(27), checked by computer).

**Proof outline.** These are the same steps as in your proof, with 14 replaced by k.

1. *Pairs and single players.* For a pair P, every player in D(P) loses to at least k others in D(P), so
   |D(P)| ≥ 2k + 1. In the same way every player loses at least 4k + 3 games. Call P *tight* if |D(P)| = 2k + 1.
2. *Fixed-player count.* Let P be tight and r in D(P). Count the triples inside D(P) that contain r, each with its
   winners:

   k²(2k - 1) ≤ k · C(k - 1, 2) + C(k, 2) · (d⁻(r) - k),

   so d⁻(r) ≥ 4k + 4 + 2/(k - 1). For k ≥ 3 this means d⁻(r) ≥ 4k + 5. (At k = 14: 5292 ≤ 1092 + 91(d⁻(r) - 14).)
3. *Minimum of 4k + 3 losses.* If v loses exactly 4k + 3 games, then every pair {a, v} with a beating v is tight, so
   everyone who beats v loses at least 4k + 5 games. Counting games from N⁻(v) to N⁺(v) gives

   (2k + 1)(N - 4k - 4) ≤ (4k + 3)(N - 6k - 8), so N ≥ 8k + 11 - 1/(k + 1).
4. *Minimum of 4k + 4 losses.* A player with exactly 4k + 4 losses is beaten by at most 2 other players with exactly
   4k + 4 losses. So there are at most 5 such players.
5. *End.* If N ≤ 8k + 10, step 3 shows every player loses at least 4k + 4 games, so N ≥ 8k + 9. The total excess
   N(N - 8k - 9)/2 then forces at least 4k + 5 players with exactly 4k + 4 losses, which contradicts step 4.

## 2. The doubly regular case at 123 players is already ruled out

**Theorem B.** If k ≥ 3, no doubly regular tournament on 8k + 11 players has P_k. In particular, no doubly regular
tournament on 123 players has 14 common winners for every triple.

**Proof outline.** Write N = 8k + 11 = 4t + 3 with t = 2k + 2. In a doubly regular tournament every pair has exactly
t common winners. For a triple Y let a = |D(Y)| and b = the number of players beaten by all of Y. Then a + b = t - 1
for a transitive triple and a + b = t for a cyclic one. Two counts hold exactly:

- the sum of C(a, 2) over all triples equals C(N, 2) · C(t, 3);
- the sum of C(a, 3) over all triples equals the sum of C(b, 3).

If every a ≥ k, the second count forces a to be k or k + 1 on transitive triples, and k, k + 1 or k + 2 on cyclic
triples, with the same number p of cyclic triples at a = k and at a = k + 2. The first count then gives

p = (8k + 11)(4k + 5) · k(k + 1) / 6.

But there are only (8k + 11)(4k + 5)(2k + 3)/3 cyclic triples, and 2p cannot be larger than that. This needs
k² - k - 3 ≤ 0, which is false for k ≥ 3. At k = 14, p would be 262,605, but there are only 77,531 cyclic triples.

## 3. What is missing for f(5) ≥ 124

Your cross-level count shows that an S_5 tournament on at most 132 players has P_14 (a triple with 13 winners needs
6 · C(13, 4) = 4290 ≤ (N - 16) · 35 + 195, so N ≥ 133). So an S_5 tournament on 123 players has P_14, and by
Theorem B it is not doubly regular. Therefore f(5) ≥ 124 would follow from one more step:

> Every tournament on 123 = 8k + 11 players with P_14 (or with full S_5) is doubly regular.

For k = 5 (51 players) this step is proved in Section 7 of my paper. There, every tight pair P has
J(P) = sum over r in D(P) of (d⁻(r) - 25) at least 3, using a counting identity taken mod 4. A rank argument then
shows the tournament is regular and every pair has exactly 12 common winners. This argument has not been written for
k = 14, where the mod 4 step becomes mod 13. **This step is open.** Full S_5 also gives every 4-set at least 6
common winners, which the k = 5 proof did not have, so it may help.

## 4. Computer results on the upper bound side

These are computer searches, not proofs.

- **No cyclotomic tournament on a prime or prime power between 121 and 329 has S_5.** For primes, every odd-order
  subgroup was checked except nine cases: subgroup size 3 for p = 223, 229, 241, 271, 277, 283, 307, 313, and
  subgroup size 5 for p = 311. For 121, 125, 169, 243 and 289, index up to 28 was checked. So among these symmetric
  constructions, nothing beats the Paley tournament on 331 players. (The Paley tournament on 311 players fails S_5,
  for example at the set {0, 1, 4, 113, 141}.)
- **The 6-winner bound for 4-sets can be met inside an S_5 tournament.** Adding 4 players to the Paley tournament on
  331 players gives an S_5 tournament on 335 players with a 4-set that has exactly 6 common winners.

## 5. Status

Theorems A and B were proved on 10 November 2026 and checked again on 12 November by a separate Claude run. The
results in Section 4 come from our own search code, with an independent checker. Nothing here has been refereed.
