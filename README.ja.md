# どちらの二次形式が、より頻繁に素数の6分の1を超えるか

$u^2+uv+6v^2$（判別式 $-23$）と $u^2+uv+21v^2$（$-83$）で表せる素数は、それぞれ極限で全素数の6分の1を占めます。**四つの $L$ 関数に一般化リーマン予想（GRH）を仮定すると、6分の1を厳密に超えている時間の下側対数密度が、後者では前者の上側対数密度より大きくなります。** 仮定するのは各判別式の二次ディリクレ $L$ 関数と重さ1の二面体型 $L$ 関数の GRH です。零点の虚部の線形独立性も、どちらかの先行割合が極限に収束することも仮定しません。[English](README.md)

## 先行割合の比較

| 数値による根拠 | 差の下界（パーセントポイント） | 公開資料で確かめられること |
|---|---:|---|
| 保存した4件の証明用データ | $0.454329938941974452977671$ 以上 | 4ファイルのハッシュを確かめ、$-83$ の下限から $-23$ の上限を有理数として厳密に引く。[固定版の数値記録](https://github.com/sugish/prime-race-23-83/blob/7fa1ba2ba72d5f88b160e985c61bcb4ec34ee0b1/records/release26.json) |
| 公開入力からの再計算 | $0.285363485965$ 超 | 多項式と零点のデータから、87区画を用いる $-23$ の上限と、別の $-83$ の下限を再計算する。[固定版の計算と上下限](https://github.com/sugish/prime-race-23-83/blob/7fa1ba2ba72d5f88b160e985c61bcb4ec34ee0b1/replay/strong23.md#compare-with-the-recomputed-lower-bound) |

一行目の「第26版」は数値証明の台帳の版です。公開リポジトリには4件の端点ファイルと、元の台帳全体のハッシュが収録されています。二行目は $-23$ に対してより強い上限を、$-83$ に対しては一行目より小さい下限を使います。GRH の仮定は共通です。[二つの計算で追試できる範囲](VERIFICATION.md#release-26-and-the-recomputed-upper-bound)

![一行目の上下界。−23 の上側対数密度は3.805%未満、−83 の下側対数密度は4.259%超で、二つの範囲が離れています。](figures/density-bounds.png)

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
