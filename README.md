# Recovering complete bipartite graphs from resistance data

**Yusuke Saito** · 11 December 2026 · AI-assisted with OpenAI Codex · Unrefereed

[Paper (PDF)](paper/main.pdf) · [Proof and sources](research.md) · [LaTeX](paper/main.tex) · [Verification runs](https://github.com/retortpasta/complete-bipartite-resistance-spectrum/actions) · [Research index](https://github.com/retortpasta/integer-sequence-proofs/blob/main/SEVEN.md)

## 合成抵抗だけで完全二部グラフを特定する

原論文の予想4.1について、一方の部が3頂点なら相手の部の大きさにかかわらず一意性を証明しました。一般にも m > n ≥ 3 で 3m ≥ 7n + 4 なら成立します。比較相手も二部グラフであれば、すべての m, n で一意性が成立します。

## Reproduction

Run from the repository root with Python 3.11 or later. The full computations and compiler requirements are described in [the research note](research.md).

```sh
python3 -I -B verify.py
```

Rebuild the paper from the repository root with XeLaTeX and the Latin Modern fonts.

```sh
xelatex -output-directory=paper paper/main.tex
xelatex -output-directory=paper paper/main.tex
```
