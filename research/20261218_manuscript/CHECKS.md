# RafaMori 論文の校正・検証記録

## 2026年12月20日　図の改訂、TS探索の記載と付録の整理

図1・2を幅7インチ、600 dpiで再作図した。旧版との比較では棒グラフの14区間、散布図の8点、数値ラベル65件が一致した。縮小時の文字、化学構造、軸、単位を目視で確認した。

dmf-g16で候補を求めてTSを最適化した手順は著者の説明に基づく。旧付録A.1とA.2を削除し、[軌道別の値](data/orbitals.csv)と[78候補の相関・順位](data/orbitals78.csv)を付録Cに残した。3.1節で示すC20–O22のσ–π成分は、ねじれ3種との最小決定係数で2位、四面体化との決定係数で15位である。ねじれとの相関で1位の項は2位の和に含まれる。

表6件の数値129か所、リンク42件、数式256か所を確認した。ZIPから再生成したCSV 16件と図2枚は元のファイルと一致した。yomiyasuの見直し候補は前稿と最終稿で各5件。見出し2件と読点3件は今回の指定範囲外のため維持した。

yomiyasu-check: executed via=verify run=20261220T105303Z-31c4de54 attempt=2 final=sha256:5d70fe233435 mode=rewrite doc_type=paper reader=expert checks=lint,diff,materials meaning_risk=24 replay=skipped

## 2026年12月20日　表1の三次元構造と置換基の区別、本文の表の整理

表1の三次元構造は置換部位以外の原子座標が両分子で共通かどうかで区別した。2〜6位のHとFの並びを[各分子の置換位置](data/systems.csv)に照合した。旧表2、3を削除し、IRCの仕事を示す旧表4は数値を変えずに表2とした。本文と付録の参照先を確認した。

表7件の数値157か所、リンク41件、数式289か所を確認した。ZIPから再生成したCSV 16件と図2枚は元のファイルと一致した。yomiyasuの見直し候補は前稿と最終稿で各5件。見出し2件と読点3件は指定範囲外のため維持した。

yomiyasu-check: executed via=verify run=20261220T104243Z-7b99aeaa attempt=2 final=sha256:4d3051bd56ec mode=rewrite doc_type=paper reader=expert checks=lint,diff,materials meaning_risk=20 replay=skipped

## 2026年12月20日　考察の短縮

[軌道別の電子共有](data/orbitals.csv)で反応物とTSを比べた。面外成分は4分子で増加し、面内成分との和はMoriPFとRAFA16で増加、RAFA14とRAFA15で減少した。TSでの和はC20–O22の電子共有の平均0.083%で、[力定数](data/systems.csv)との相関係数はねじれ3種で+0.984〜+0.999、四面体化で−0.939であった。3.1の計算結果はこの区別を保って1段落にまとめ、3.2は定性的な議論に絞った。

表9件の数値209か所、リンク41件、数式302か所を確認した。ZIPから再生成したCSV 16件と図2枚は元のファイルと一致した。yomiyasuの見直し候補は前稿と最終稿で各5件。指定範囲外の見出し2件と読点3件は維持した。

yomiyasu-check: executed via=verify run=20261220T103332Z-f7e2eb08 attempt=2 final=sha256:2fe6bf201add mode=rewrite doc_type=paper reader=expert checks=lint,diff,materials meaning_risk=11 replay=skipped

## 2026年12月20日　表1の比較条件と考察の構成

表1の「Fの位置」は、[各分子の置換位置](data/systems.csv)から求めた追加の2か所と照合した。上段は[各分子の安定構造の比較](data/optimized_5F_minus_3F.csv)、下段は[置換した2原子以外を動かさずに比べた12通りの結果](data/fixed_R_5F_minus_3F.csv)から数値を確認した。考察を軌道の混合とTSの硬さ、フッ素の誘起効果と他の離脱基への応用の2節に分けた。

表9件の数値209か所、リンク41件、数式315か所を確認した。ZIPの展開後に再生成したCSV 16件と図2枚は元のファイルと一致した。yomiyasuで表現・書式、差分、資料、最終稿を照合した。硬化と勢いの検査は候補なし。前稿と最終稿の各5件は見出し2件、序論と2.1の読点3件で、指定箇所以外のため維持した。

yomiyasu-check: executed via=verify run=20261220T102810Z-fd0c2ba7 attempt=2 final=sha256:02ff44083d0b mode=rewrite doc_type=paper reader=expert checks=lint,diff,materials meaning_risk=12 replay=skipped

## 2026年12月20日　力定数とTS構造の相関

[54指標と力定数4種の相関](data/geometry54_stiffness.csv)を4分子で再集計した。ねじれ力定数3種すべてで決定係数0.90以上の14指標に、図2Aの6指標すべてが含まれる。6指標を選んだ条件はMethods 4.5と付録A.3に示した。2.3bでは力定数とTS構造、2.4では同じ構造指標とTS位置および仕事の相関を述べた。

表の数値209か所、リンク41件、数式310か所を確認。ZIPから再生成したCSV 16件と図2枚は配布元と一致した。yomiyasuで表現・書式、差分、資料、最終稿を照合した。硬化と勢いの検査は候補なし。前稿と最終稿の各5件は見出し2件、序論と2.1の読点3件で、いずれも指定箇所以外のため維持した。

yomiyasu-check: executed via=verify run=20261220T101958Z-ad33624a attempt=2 final=sha256:96fa21aa37b9 mode=rewrite doc_type=paper reader=expert checks=lint,diff,materials meaning_risk=11 replay=skipped

## 2026年12月20日　IRCの電子エネルギーと対称性の低下

- [表4の再計算](data/symmetry_work.csv)では各分子のC20とN45の仕事をIRC区間の電子エネルギー上昇で割り、50.17〜51.99%を得た。RAFA15とMoriPFの差同士の比は51.8%。活性化自由エネルギー差に対する比は付録Bに残した。
- C20–N45距離が2.55 Åから2.05 Åになる区間で、3つの結合角の和が360°から外れる大きさは0.35〜0.56°から6.70〜7.69°へと増加した。区間の仕事はこの変形と同時に生じる全寄与を含み、軌道混合のみのエネルギーは未分離。
- [既存のIAO・IBO解析](../../analysis4_force/research/20261112_fluoroorganic_mechanisms/IAO_F_sites.csv)を再利用し、反応物とTSの計28件で[フッ素の面外2p軌道の占有数](data/fluorine.csv)を保存済み密度行列に照合した。占有軌道のエネルギー差に基づく解釈は仮説とした。
- 表9件の数値209か所、リンク40件、数式308か所を確認。ZIPから再生成したCSV 15件と図2枚は元のファイルと一致した。yomiyasuの表現・書式、前稿との差分、資料、最終稿の照合を実施した。硬化と勢いの検査は候補なし。見直し候補は前稿と最終稿で各5件。見出し2件、序論の読点2件と全原子の仕事を示す読点1件を維持した。

yomiyasu-check: executed via=verify run=20261220T083247Z-8920e0aa attempt=2 final=sha256:d0bd0977315c mode=rewrite doc_type=paper reader=expert checks=lint,diff,materials meaning_risk=23 replay=skipped

## 2026年12月20日　生成物を基準としたTSの位置と力学的仕事

[4分子の数値](data/systems.csv)から再計算したTSでのC20–N45距離とΔq、Δτ₄、ΔG‡の相関係数は順に+0.970、+0.983、−0.950であった。[54指標の相関](data/geometry54.csv)で順位と選択条件を照合した。要旨では相対誤差0.67%の対象をIRC区間の電子エネルギー上昇とした。RAFA15とMoriPFの仕事差1.137 kcal mol⁻¹を[活性化自由エネルギー差](data/barrier_vs_MoriPF.csv)3.980 kcal mol⁻¹で割った比は28.6%である。

表の数値209か所、ローカルリンク36件、数式304か所を確認した。配布用ZIPを展開して再生成した図2枚とCSV 13件は配布元と一致した。yomiyasuで表現・書式、前稿との差分、資料と最終稿を照合した。硬化の検査は参考2件、勢いの検査は候補なし。見直し候補は4件から5件になった。追加の読点は、全原子の仕事と比較区間を区切るために残した。

yomiyasu-check: executed via=verify run=20261220T082222Z-86959a0e attempt=2 final=sha256:bf9af375ca7f mode=rewrite doc_type=paper reader=expert checks=lint,diff,materials meaning_risk=11 replay=skipped

## 2026年12月20日　力定数と構造指標の選択

著者の修正を含む原稿を基に2.3節と表2、Methods 4.3、付録A.4を修正した。[54指標と5項目の相関](data/geometry54.csv)の270組を確認し、5項目すべてで $r^2\geq 0.90$ となる6指標を確認した。[4分子の値](data/systems.csv)から $k_q$ と5項目の相関を再計算し、[相関行列](data/pearson.csv)と照合した。

表の数値209か所、ローカルリンク36件、数式296か所を確認した。ZIPから再生成したCSV 13件とPNG 2枚は配布元とバイト単位で一致した。yomiyasuで表現・書式、著者修正版との差分、資料、最終稿を照合した。硬化と勢いの検査は候補なし。原文と最終稿の見直し候補は各4件で、見出し2件と確定した序論の読点2件を維持した。

yomiyasu-check: executed via=verify run=20261220T081532Z-95e634e1 attempt=2 final=sha256:71c68d220759 mode=rewrite doc_type=paper reader=expert checks=lint,diff,materials meaning_risk=7 replay=skipped

## 2026年12月19日　前稿の確認

[改訂稿](RafaMori.md)では、フッ素置換による四面体化に対するTSの軟化、早期化、カルボニル付加の促進を表題と要旨の主題とした。確定したIntroductionと引用文献は前稿と全文一致した。化学の追加文献調査と新たな電子状態計算は行っていない。保存済みの密度行列、ヘッセ行列、IRCに沿った計算値を再解析した。

## 結論を左右する数値とその範囲

| 論点 | 照合結果 |
|---|---|
| 電子分布の移動 | [最適化した反応物](data/optimized_5F_minus_3F.csv)で3比較、[固定した反応物骨格](data/fixed_R_5F_minus_3F.csv)で12比較。相殺率は各63.2〜78.0%、82.1〜99.9%。電子共有の増減から移動の向きを解釈した。個別に最適化したTSでは対RAFA15で両結合の電子共有が増えた。 |
| 軟化の方向 | [局所力定数16種](data/local16.csv)を照合した。MoriPFでは3種のねじれ力定数が最大で、四面体化の力定数 $k_q$ が最小。$k_{\tau_4}$ はRAFA14で最小だった。 |
| 相関と対称性 | [12構造の軌道成分](data/orbitals.csv)では面外成分だけが反応物からTSにかけて全4分子で増加した。軌道の混合によるねじれの硬化は機構仮説。分子間の相関と、同一分子の反応前後の変化を区別した。 |
| 原子仕事 | [各分子の集計](data/systems.csv)で全原子仕事と同じIRC区間の電子エネルギー上昇を照合した。再現率99.88〜100.67%。57原子のうちC20とN45の仕事の和は50.22〜51.65%。 |
| 活性化自由エネルギー | [差の内訳](data/barrier_vs_MoriPF.csv)のRAFA15行で、IRC始点までの差3.3807、2原子の仕事差1.1369、他の仕事差1.0580、積分残差の差0.0016、補正差−1.5975を合計すると3.9797 kcal mol⁻¹。C20とN45は全原子仕事の差の51.8%、活性化自由エネルギーの差の28.6%を占める。 |
| 置換位置 | [単独置換](data/fixed_sites_5F_minus_4F.csv)でHからFへの置換に符号をそろえた。固定骨格でオルト、メタ、パラの電子障壁差は順に−0.727、−0.408、−0.198 kcal mol⁻¹。構造緩和後の活性化自由エネルギーに対する各位置の寄与は未分離。 |

## 論文としての見直し

- [Scientific Writing](https://github.com/K-Dense-AI/scientific-agent-skills/blob/main/skills/scientific-writing/SKILL.md) の構成指針を参照した。2.1は図1Bの機構、図1Cの位置効果の順とし、TSの位置を生成物から測る根拠は2.4に移した。2.3を硬さの比較と構造との相関に分けた。
- [図1](fig1_overview.png)の点線は電子共有から力定数への因果仮説、両矢印は分子間の相関を示す。[図2](fig2_structure_work.png)では相関の符号と原子仕事の内訳を確認した。図2Aの6指標は同じ4分子の四面体化の差、仕事、障壁との相関で選んだため、候補数・順位・重複を付録Aに示した。
- 面外軌道との混合は鏡映対称性を仮定した極限で禁制となる。実際の分子では反応物にも小さい面外成分がある。力の積分と電子エネルギー差の一致は、積分区間のエネルギー収支を検証する。誘起効果から力定数、TSの位置を経て障壁が低下する因果関係の全体には、配座や静電相互作用などの影響が残る。
- 確定した序論の「全く有効でない」という一般化と、コープ転移の電子分布に関する記述は原文を維持した。その妥当性は今回の4分子の計算では検証していない。

## 検算と提出ファイル

本文・付録の表9件の構造と数値209か所を集計値に照合し、丸め桁まで一致した。ローカルリンク36件の参照先を確認し、数式265か所をKaTeXで警告・エラーなく処理できた。[配布用ZIP](RafaMori_MD.zip)には論文、図、集計表、解析・作図コードとその入力データを収録した。別のディレクトリに展開し、[解析](analyze.py)と[作図](figures.py)を実行した。再生成したCSV 13件とPNG 2枚がいずれも配布元とバイト単位で一致した。

## 日本語の校正記録

- 書き手は研究者、読み手は化学分野の研究者と想定。場面は日本語論文の改訂。
- yomiyasuの論文向け検査で表現・書式、前稿との差分、資料との照合、最終稿の照合を実施。実行しなかった検査はなし。
- 硬化と勢いの検査はいずれも候補なし。見直し候補は前稿4件、最終稿4件。論文の見出し「要旨」「引用文献」と、確定した序論の読点2か所を維持した。件数は文章の評価点ではない。
- 差分の候補は、図1B・Cの入れ替え、表4の列の変更、仕事の差と補正の符号、比較の分母、軌道成分の算出、変数の順位、数式・ファイル名を原データと照合した。ハモンド仮説は予想の根拠として述べ、仮説と今回の計算結果を区別した。

yomiyasu-check: executed via=verify run=20261219T065042Z-01d4aa93 attempt=2 final=sha256:c093d7f04b28 mode=rewrite doc_type=paper reader=expert checks=lint,diff,materials meaning_risk=86 replay=skipped
