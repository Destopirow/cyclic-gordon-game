# Cyclic Gordon game: exact terminal lengths, affine replies, and endgame counts

The Gordon–Isbell game on the cycle of length N starts at vertex 0.
On each move, take a nonzero step size not used before and land on a
vertex not previously visited. A terminal play is a history with no
legal next move. Its existence does not identify the optimal winner.

**Exact terminal spectrum.** For even N≥2, any length from N/2
to N−1 can be terminal. For odd N≥9, it is every length from
(N−1)/2 to N−2. For N=1, 3, 5, 7 the spectra are
{0}, {1}, {3}, {4,5} respectively.

**Affine opening.** For every prime p≥5, any fixed affine function
of the preceding White step has a legal White line on which Black's
proposal is illegal by move four. We do not rule out more adaptive
strategies or settle Isbell's prime-order winning-player conjecture.

**Abstract endgames.** At fixed remaining size, the number of
normalized abstract states of each Grundy value is eventually
polynomial in p. The exact formulas through four remaining moves
are supplied (p≥11). For example, the four-step Grundy-3 count is
(p−1)(8p−59). The census does not claim those states are all reachable
from the initial position.

## 中文摘要

在一个环上轮流走，每次不能重复步长，也不能落到已经到过的点。
本文算清所有可能的结束步数，并证明：任意素数 p≥5 时，黑方若固定
用白方上一步的仿射函数来回招，白方至迟第四手就能让这个规则
报出非法步。这不是判定谁有必胜策略。文章还按 Grundy 数分类
了几类小残局，区分抽象状态和实战可达状态。

[完整证明与既有研究](GORDON_CYCLIC.md) ·
[Niu 原论文，arXiv:2612.15582](https://arxiv.org/abs/2612.15582v1) ·
[Cattell 的路径定理](https://www.sciencedirect.com/science/article/pii/S0012365X07001215)

The constructive spectrum relies on the established prescribed-endpoint
graceful permutation theorem. Niu's finite affine checks and published
winner data are credited; they are not claimed as new results.

## Replay

No external solver is needed. The mathematical arguments apply at all
stated sizes; these small scripts check finite consequences separately.

```sh
sha256sum -c SHA256SUMS
python3 -B verify_plays.py
python3 -B endgames.py
python3 -B verify_independent.py
g++ -std=c++17 -O2 -Wall -Wextra -pedantic verify_endgames.cpp -o /tmp/verify-gordon-endgames
/tmp/verify-gordon-endgames
```

The separate Python regression enumerates whole histories for orders
1–11, checks affine replies for primes 5–43, and uses absolute
positions rather than normalized offsets to count four-step states
at p=7 and p=11. This research note is not journal-refereed.

Keywords: Gordon game, Gordon–Isbell game, Isbell conjecture,
cyclic group, terminal spectrum, maximal play, partial directed terrace,
graceful permutation, affine reply, Sprague–Grundy, endgame,
characteristic polynomial, arXiv:2612.15582.
