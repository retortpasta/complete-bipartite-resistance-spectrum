# Complete bipartite graphs are determined by their resistance spectra

**Yusuke Saito · 13 December 2026 · AI-assisted with OpenAI Codex · Unrefereed manuscript**

[Paper (PDF)](paper/main.pdf) · [Proof in Markdown](research.md) · [LaTeX source](paper/main.tex) · [Verification runs](https://github.com/retortpasta/complete-bipartite-resistance-spectrum/actions) · [Research index](https://github.com/retortpasta/integer-sequence-proofs/blob/main/SEVEN.md)

## Result

We give a proposed proof of [Conjecture 4.1 of Liu, Pan, Jin and Li](https://arxiv.org/html/2512.14195v1#S4) for **all positive integers $m,n$**. Among finite connected simple graphs with one ohm on every edge, the multiset of all unordered pairwise effective resistances determines $K_{m,n}$ up to isomorphism. The competing graph can be any connected simple graph.

The proof identifies the two vertex classes by their resistance values. With a gap of two between part sizes, degrees determine the high-degree class. For a gap of at least three, Sections 5 and 6 exclude any vertex that participates in both a shortest and a longest pair. The numbers of pairs then force the partition. The last step recovers the Laplacian from the labeled resistances.

## 合成抵抗の一覧から完全二部グラフを特定する

すべての辺に1Ωの抵抗を置き、各頂点ペアの合成抵抗を測ります。どのペアで測ったかを消し、抵抗値と出現回数だけを残しても、元のグラフが完全二部グラフなら配線が一意に決まる、という予想です。頂点名の付け替えによる違いは同一視します。

たとえば前版で未解決だった $K_{7,5}$ では、次の66個の測定値が得られます。

| 合成抵抗 | 出現回数 | 復元した配置での位置 |
|---|---:|---|
| $2/7$ Ω | 10 | 5頂点の側の内部 |
| $11/35$ Ω | 35 | 2つの側をまたぐペア |
| $2/5$ Ω | 21 | 7頂点の側の内部 |

今回の原稿では、同じ一覧を生む任意の連結単純グラフからこの分割を復元できることを、両側の頂点数が任意の正整数の場合に示します。初稿は2026年12月11日公開、一般の場合を扱う改訂稿は同月13日公開です。外部査読前の証明案です。

## Reproduction

Run the following from the repository root with Python 3.11 or later. Both scripts use the standard library and exact arithmetic.

~~~sh
python3 -I -B verify.py
python3 -I -B check_algebra.py
~~~

The first script reconstructs sample networks from their labeled resistance matrices and checks the local identity. It also retains the earlier threshold calculation. The second checks algebraic expansions by polynomial interpolation and exercises the trace bounds on 22,200 parameter pairs. The general theorem rests on the analytic proof in the manuscript. These checks cover specific calculations.

The [earlier partial result](https://github.com/retortpasta/complete-bipartite-resistance-spectrum/tree/8b1f4ec8367eec994ea790164b6199f7f7775684) also includes a finite census. To repeat it, install nauty and a C++17 compiler with 128-bit integers, then run the following command. The [independent check of the earlier census](AUDIT.md) records a second implementation.

~~~sh
python3 -I -B run_census.py
~~~

To rebuild the paper with XeLaTeX and the Latin Modern fonts, run both passes from the repository root.

~~~sh
xelatex -output-directory=paper paper/main.tex
xelatex -output-directory=paper paper/main.tex
~~~
