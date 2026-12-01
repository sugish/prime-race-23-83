# どちらの二次形式が、より頻繁に素数の6分の1を超えるか

$u^2+uv+6v^2$（判別式 $-23$）と $u^2+uv+21v^2$（$-83$）で表せる素数は、それぞれ極限で全素数の6分の1を占めます。**四つの $L$ 関数に一般化リーマン予想（GRH）を仮定すると、6分の1を厳密に超えている時間の下側対数密度が、後者では前者の上側対数密度より大きくなります。** 仮定するのは各判別式の二次ディリクレ $L$ 関数と重さ1の二面体型 $L$ 関数の GRH です。零点の虚部の線形独立性も、どちらかの先行割合が極限に収束することも仮定しません。[English](README.md)

**英文研究稿**　Hiroki Sugishita, *Logarithmic lead densities for the principal forms of discriminants −23 and −83*（2026年12月1日）。定理1.1は公開入力から再計算できる端点を用いて、二つの先行割合に **0.285363485965ポイントを超える差** があることを示します。第2〜4節で算術的な還元、同点を含む厳密な先行条件への移行、数値証明を順に読めます。[閲覧・引用用の固定版PDF](https://github.com/sugish/prime-race-23-83/blob/746d12ce24eb9d9266055c9e133c4820f3409e46/paper/lead-densities.pdf)・[LaTeXソース](paper/)・[両端点の再計算手順](VERIFICATION.md#reproducing-the-two-rows)

## 先行割合の比較

差は $-83$ の下側対数密度から $-23$ の上側対数密度を引いた値です。単位はパーセントポイントで、二行とも上記の四つの GRH を仮定します。コマンドはリポジトリのルートで Python 3.11 以降を使って実行してください。`uv` はスクリプトで指定した区間演算ライブラリを用意します。

| 検算の対象とコマンド | $-23$ の上界（%） | $-83$ の下界（%） | 差（ポイント） |
|---|---:|---:|---:|
| [保存済みの4件の端点を検算](records/release26.json)<br>`python verify.py` | $\le 3.804748297350487884022329$ | $\ge 4.259078236292462337$ | $\ge 0.454329938941974452977671$ |
| [公開入力から両端を再計算](replay/strong23.md#compare-with-the-recomputed-lower-bound)<br>`uv run replay/strong23.py`<br>`uv run replay/selected_full.py` | $<3.801577671195$ | $\ge 4.086941157160$ | $>0.285363485965$ |

![二組の上下界を同じ目盛りに表示。保存端点は約3.80475%と4.25908%、再計算端点は約3.80158%と4.08694%。左向きの矢印は−23の上界、右向きは−83の下界を表す。](figures/density-bounds.png)

一行目のコマンドは4件の端点ファイルのハッシュを確かめ、採用した上下界の差を出力します。二行目では `strong23.py` の最終行から $-23$ の上界を、`selected_full.py` の **`D=-83`** の欄から下向きに丸めた下界を読み取ります。二行目は $-23$ の上界が改善しますが、$-83$ の下界も下がるため、保証できる差は小さくなります。[入力・期待する出力・CIログ](VERIFICATION.md#reproducing-the-two-rows)

## 先行研究と今回の貢献

Ng は同じ二つの判別式を扱い、一つのフロベニウス共役類と全素数との比較式を与えました。またリーマン予想と零点の線形独立性を仮定して、各数体の中で共役類どうしの先行頻度を計算しています。平方剰余の素数レースでは、Fiorilli が GRH と線形独立性より弱い零点重複度の条件から密度を評価しました。今回の比較は、**二つの数体に共通の「全素数の6分の1」という基準**で行います。同点を含めて成立する多項式不等式と、必要な零点間の有限個の関係の検査、残る振動の二乗平均評価を組み合わせ、実際の素数を数えたときの厳密な先行頻度に上下界を与えます。[Ng 第5章](https://www.cs.uleth.ca/~nathanng/RESEARCH/phd.thesis.pdf)・[Fiorilli 第2節](https://arxiv.org/html/1210.6946#S2)・[−23 の上限の導出](https://github.com/sugish/prime-race-23-83/blob/7fa1ba2ba72d5f88b160e985c61bcb4ec34ee0b1/replay/strong23-transfer.md)・[−83 の下限の導出](https://github.com/sugish/prime-race-23-83/blob/7fa1ba2ba72d5f88b160e985c61bcb4ec34ee0b1/replay/selected-transfer.md)

## 初めて6分の1を超える素数

$-83$ の形式が初めて先行するのは **2,539** で、371個の素数のうち62個を表します。$-23$ の形式は **1,959,241** で初めて先行し、146,133個のうち24,356個を表します。二つとも有限の整数計算で、GRH を必要としません。$-83$ の初回先行については素数と表現可能性の定義から出発する Lean 証明もあります。[有限計算の手順](VERIFICATION.md#choose-a-check)・[固定版の Lean 証明](https://github.com/sugish/prime-race-23-83/blob/7fa1ba2ba72d5f88b160e985c61bcb4ec34ee0b1/lean/finite/First83.lean)

## 「頻繁に」の意味

$A_D(x)$ は判別式 $D$ の形式で表せる $x$ 以下の素数の個数で、同じ素数を一度だけ数えます。対数目盛での先行割合を

$$
d_D(X)=\frac{1}{\log X}\int_2^X \mathbf{1}_{\{6A_D(x)>\pi(x)\}}\,\frac{dx}{x}
$$

と定義します。$x$ から $2x$ までの区間はどこでも同じ重みを持ち、同点での寄与はゼロです。表の差は $100(\liminf_{X\to\infty} d_{-83}(X)-\limsup_{X\to\infty} d_{-23}(X))$ です。[素数の個数と解析的な評価を結ぶ式](VERIFICATION.md#what-links-the-calculation-to-primes)

## 手元で確かめる

リポジトリのルートで、Python 3.11 以降の標準ライブラリを使って実行できます。両形式の初回先行点を素数から数え直し、保存した4件の証明用データと最後の有理数不等式を検算します。

~~~sh
python verify.py
~~~

Lean は数値証明から与えた上下限の向きと差を検証します。零点から厳密な先行頻度を導く解析と区間計算については別に手順を用意しています。[Lean の実行手順と範囲](lean/README.md)・[数値証明の再計算](replay/strong23.md)

## 検算してほしい箇所

独立した確認を歓迎します。とくに、高いところで零点が重複したり二つの関数が同じ零点を持ったりする場合の分散上限と、先行割合を評価する多項式不等式が同点でも成立する点です。同じ仮定でこの二つの厳密な先行頻度に順序を付けた先行研究も探しています。[検算の問い](VERIFICATION.md#questions-for-an-independent-review)

## 研究の出発点

研究の初期には `lsernau/grh-lean` の短縮版を用い、零点に関する定理を法23・83の二次指標に適用しました。どれほど先でも偏差が基準を超えうることを示す Landau の補題から、各形式が6分の1を上回って過ごす時間の長さという問いに進みました。[参照した零点定理](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/Main.lean#L10)・[Landau の補題](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh-compact/src/Lib/Analytic/Landau/PolarLandau.lean#L88)
