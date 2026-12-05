/* taskpane.js — 統計解析アドインの UI ロジック
 * Excel 内（Office.js が使える場合）は選択範囲から読み込み、
 * 使えない環境（ブラウザ単体のデモ）では貼り付けデータで動作する。
 */
(function () {
  "use strict";
  var S = window.StatsLib;
  var excelMode = false;
  var currentGrid = null;   // 2次元配列（文字列セル）
  var lastResult = null;

  /* ---------- 手法定義 ---------- */
  var ALT = [
    { id: "alternative", label: "対立仮説", type: "select", value: "two-sided",
      options: [["two-sided", "両側"], ["greater", "片側（大）"], ["less", "片側（小）"]] }
  ];
  var CONF = [{ id: "conf", label: "信頼水準", type: "number", value: 0.95, step: 0.01 }];

  var METHODS = [
    { id: "describe", cat: "基本統計", name: "記述統計量", format: "single",
      help: "1列の数値データ。平均・分散・標準偏差・中央値・四分位数・歪度・尖度などを計算します。",
      run: function (d) { return S.describe(d.values); } },
    { id: "frequency", cat: "基本統計", name: "度数分布", format: "single",
      help: "1列の数値データ。階級数は Sturges の公式、階級幅は自動で丸めます（指定も可）。",
      params: [
        { id: "classCount", label: "階級数（空欄=自動）", type: "number", value: "" },
        { id: "classWidth", label: "階級幅（空欄=自動）", type: "number", value: "" }
      ],
      run: function (d, p) {
        return S.frequency(d.values, {
          classCount: p.classCount ? parseInt(p.classCount, 10) : undefined,
          classWidth: p.classWidth ? parseFloat(p.classWidth) : undefined
        });
      } },
    { id: "grubbs", cat: "基本統計", name: "外れ値検定（Grubbs）", format: "single",
      help: "1列の数値データ。最も平均から離れた1点が外れ値かどうかを両側で検定します。",
      run: function (d) { return S.grubbs(d.values); } },
    { id: "jarqueBera", cat: "基本統計", name: "正規性の検定（Jarque-Bera）", format: "single",
      help: "1列の数値データ。歪度と尖度から正規分布への適合を検定します。",
      run: function (d) { return S.jarqueBera(d.values); } },
    { id: "corr", cat: "基本統計", name: "相関行列", format: "multiCols",
      help: "2列以上の数値データ。先頭行が文字なら変数名として使います。欠損のある行は除外します。",
      run: function (d) { return S.correlationMatrix(d.cols, d.labels); } },
    { id: "pcorr", cat: "基本統計", name: "偏相関行列", format: "multiCols",
      help: "2列以上の数値データ。他の全変数の影響を取り除いた相関を計算します。",
      run: function (d) { return S.partialCorrelationMatrix(d.cols, d.labels); } },
    { id: "spearman", cat: "基本統計", name: "スピアマンの順位相関行列", format: "multiCols",
      help: "2列以上の数値データ。順位に基づく相関を計算します。",
      run: function (d) { return S.spearmanMatrix(d.cols, d.labels); } },

    { id: "meanCI", cat: "推定・検定", name: "母平均の推定（信頼区間）", format: "single",
      help: "1列の数値データ。t分布に基づく母平均の信頼区間を求めます。",
      params: CONF,
      run: function (d, p) { return S.meanCI(d.values, parseFloat(p.conf) || 0.95); } },
    { id: "t1", cat: "推定・検定", name: "1標本t検定", format: "single",
      help: "1列の数値データ。母平均が基準値と異なるかを検定します。",
      params: [{ id: "mu0", label: "基準値 μ0", type: "number", value: 0 }].concat(ALT),
      run: function (d, p) { return S.tTestOneSample(d.values, parseFloat(p.mu0) || 0, p.alternative); } },
    { id: "t2", cat: "推定・検定", name: "2標本t検定", format: "twoCols",
      help: "2列の数値データ（左=第1群、右=第2群）。対応のない2群の平均の差を検定します。",
      params: [{ id: "equalVar", label: "等分散を仮定する（チェックなし=Welch）", type: "checkbox", value: false }].concat(ALT),
      run: function (d, p) { return S.tTestTwoSample(d.colA, d.colB, { equalVar: !!p.equalVar, alternative: p.alternative }); } },
    { id: "tpaired", cat: "推定・検定", name: "対応のあるt検定", format: "twoCols",
      help: "対応のある2列の数値データ（同じ行がペア）。差の平均が0かを検定します。",
      params: ALT,
      run: function (d, p) { return S.tTestPaired(d.colA, d.colB, p.alternative); } },
    { id: "ftest", cat: "推定・検定", name: "等分散性の検定（F検定）", format: "twoCols",
      help: "2列の数値データ。2群の分散が等しいかを検定します。",
      run: function (d) { return S.fTestVariances(d.colA, d.colB); } },

    { id: "mw", cat: "ノンパラメトリック検定", name: "マン=ホイットニーのU検定", format: "twoCols",
      help: "2列の数値データ。正規近似（連続性補正あり）で計算します。",
      params: ALT,
      run: function (d, p) { return S.mannWhitney(d.colA, d.colB, p.alternative); } },
    { id: "wilcoxon", cat: "ノンパラメトリック検定", name: "ウィルコクソンの符号付き順位検定", format: "twoCols",
      help: "対応のある2列の数値データ。正規近似（連続性補正あり）で計算します。",
      params: ALT,
      run: function (d, p) { return S.wilcoxonSignedRank(d.colA, d.colB, p.alternative); } },
    { id: "sign", cat: "ノンパラメトリック検定", name: "符号検定", format: "twoCols",
      help: "対応のある2列の数値データ。差の符号だけを使う検定です。",
      run: function (d) { return S.signTest(d.colA, d.colB); } },

    { id: "gof", cat: "集計表", name: "適合度のカイ二乗検定", format: "gof",
      help: "1列目=観測度数。2列目に確率（合計1になる値）を入れるとその分布との適合を、入れなければ一様分布との適合を検定します。",
      run: function (d) { return S.chiSquareGOF(d.observed, d.probs); } },
    { id: "chiind", cat: "集計表", name: "独立性のカイ二乗検定", format: "matrix",
      help: "度数の行列（クロス集計表）。行・列見出しが文字なら自動で除きます。",
      run: function (d) { return S.chiSquareIndependence(d.matrix); } },
    { id: "fisher", cat: "集計表", name: "フィッシャーの正確確率検定（2×2）", format: "matrix",
      help: "2行2列の度数表。",
      params: ALT,
      run: function (d, p) {
        if (d.matrix.length !== 2 || d.matrix[0].length !== 2) throw new Error("2行2列の表にしてください");
        return S.fisherExact(d.matrix, p.alternative);
      } },

    { id: "aov1", cat: "分散分析", name: "一元配置分散分析", format: "groups",
      help: "列ごとに群を分けた数値データ（列の長さは不揃いでOK）。先頭行が文字なら群名として使います。",
      run: function (d) { return S.anovaOneWay(d.groups, d.labels); } },
    { id: "tukey", cat: "分散分析", name: "Tukey HSD 多重比較", format: "groups",
      help: "一元配置分散分析と同じ形式。すべての群ペアを比較します。",
      params: CONF,
      run: function (d, p) { return S.tukeyHSD(d.groups, d.labels, parseFloat(p.conf) || 0.95); } },
    { id: "aov2nr", cat: "分散分析", name: "二元配置分散分析（繰り返しなし）", format: "matrix",
      help: "行=因子Aの水準、列=因子Bの水準の数値行列（各セル1件）。",
      run: function (d) { return S.anovaTwoWayNoRep(d.matrix); } },
    { id: "aov2r", cat: "分散分析", name: "二元配置分散分析（繰り返しあり）", format: "cellsDB",
      help: "3列形式：1列目=因子Aのラベル、2列目=因子Bのラベル、3列目=値。全セルで繰り返し数がそろったデータにしてください。",
      run: function (d) { return S.anovaTwoWayRep(d.cells); } },

    { id: "pca", cat: "多変量解析", name: "主成分分析", format: "multiCols",
      help: "2列以上の数値データ（列=変数、行=観測）。先頭行が文字なら変数名として使います。欠損のある行は除外します。",
      params: [{ id: "standardize", label: "標準化する（相関行列ベース）", type: "checkbox", value: true }],
      run: function (d, p) { return S.pca(d.cols, d.labels, { standardize: !!p.standardize }); } },
    { id: "cluster", cat: "多変量解析", name: "階層クラスター分析", format: "multiCols",
      help: "列=変数、行=観測の数値データ。ユークリッド距離で観測をクラスター化します。欠損のある行は除外します。",
      params: [
        { id: "linkage", label: "連結法", type: "select", value: "ward",
          options: [["ward", "ウォード法"], ["single", "最短距離法"], ["complete", "最長距離法"], ["average", "群平均法"]] },
        { id: "standardize", label: "標準化する", type: "checkbox", value: true },
        { id: "nClusters", label: "クラスター数", type: "number", value: 3 }
      ],
      run: function (d, p) {
        return S.hierarchicalCluster(d.cols, d.labels, {
          method: p.linkage, standardize: !!p.standardize,
          nClusters: parseInt(p.nClusters, 10) || 3
        });
      } },
    { id: "logit", cat: "多変量解析", name: "二項ロジスティック回帰", format: "regression",
      help: "1列目=目的変数（0/1の2値）、2列目以降=説明変数。先頭行が文字なら変数名として使います。",
      sample: "y\tx1\tx2\n0\t11\t30\n0\t13\t27\n0\t12\t33\n1\t21\t26\n0\t15\t29\n1\t23\t25\n0\t10\t31\n1\t19\t28\n0\t17\t32\n1\t24\t24\n1\t20\t27\n0\t16\t30\n1\t22\t29\n0\t14\t26\n1\t25\t25\n1\t14\t28\n0\t18\t31\n1\t26\t26\n0\t15\t33\n1\t23\t28",
      run: function (d) { return S.logisticRegression(d.y, d.xCols, d.labels); } },

    { id: "reg", cat: "回帰・管理図", name: "回帰分析（単回帰・重回帰）", format: "regression",
      help: "1列目=目的変数、2列目以降=説明変数。先頭行が文字なら変数名として使います。",
      run: function (d) { return S.regression(d.y, d.xCols, d.labels); } },
    { id: "xbarr", cat: "回帰・管理図", name: "Xbar-R 管理図", format: "matrix",
      help: "行=サブグループ、列=サブグループ内の測定値（サイズ2〜10、行ごとに同じ長さ）。",
      run: function (d) { return S.xbarR(d.matrix); } },

    /* ===== v3 追加手法 ===== */
    { id: "xbars", cat: "回帰・管理図", name: "Xbar-s 管理図", format: "matrix",
      help: "行=サブグループ、列=サブグループ内の測定値（サイズ2〜10、行ごとに同じ長さ）。",
      run: function (d) { return S.xbarS(d.matrix); } },
    { id: "pchart", cat: "回帰・管理図", name: "p 管理図", format: "twoCols",
      help: "1列目=サブグループのサイズ（検査数）、2列目=不良数。行=サブグループ。",
      sample: "100\t5\n120\t9\n100\t6\n150\t14\n100\t4\n120\t8\n100\t7\n150\t11",
      run: function (d) { return S.pChart(d.colA, d.colB); } },
    { id: "npchart", cat: "回帰・管理図", name: "np 管理図", format: "twoCols",
      help: "1列目=サブグループのサイズ（一定）、2列目=不良数。行=サブグループ。",
      sample: "50\t3\n50\t5\n50\t2\n50\t6\n50\t4\n50\t3\n50\t5\n50\t4",
      run: function (d) { return S.npChart(d.colA, d.colB); } },
    { id: "cchart", cat: "回帰・管理図", name: "c 管理図", format: "single",
      help: "一定サイズの検査単位ごとの欠陥数を1列に入力します。",
      sample: "3\n5\n2\n7\n4\n6\n3\n5\n4\n6",
      run: function (d) { return S.cChart(d.values); } },
    { id: "uchart", cat: "回帰・管理図", name: "u 管理図", format: "twoCols",
      help: "1列目=サブグループのサイズ（単位量）、2列目=欠陥数。行=サブグループ。",
      sample: "10\t5\n12\t8\n10\t6\n15\t12\n10\t4\n12\t9\n10\t5\n15\t11",
      run: function (d) { return S.uChart(d.colA, d.colB); } },

    { id: "varci", cat: "推定・検定", name: "母分散の推定（信頼区間）", format: "single",
      params: CONF,
      run: function (d, p) { return S.varianceCI(d.values, parseFloat(p.conf)); } },
    { id: "vartest", cat: "推定・検定", name: "母分散の検定（カイ二乗）", format: "single",
      params: [{ id: "sigma0sq", label: "基準値 σ0²", type: "number", value: 1, step: 0.1 }].concat(ALT),
      run: function (d, p) { return S.varianceTest(d.values, parseFloat(p.sigma0sq), p.alternative); } },
    { id: "propci", cat: "推定・検定", name: "母比率の推定（信頼区間）", format: "single",
      help: "成功=1、失敗=0 の2値データを1列に入力します。Wilson区間を主に、Wald区間とClopper-Pearson区間も表示します。",
      params: CONF,
      sample: "1\n1\n0\n1\n0\n1\n1\n1\n0\n1\n1\n0\n1\n1\n1\n0\n1\n0\n1\n1",
      run: function (d, p) { return S.proportionCI(d.values, parseFloat(p.conf)); } },
    { id: "proptest", cat: "推定・検定", name: "母比率の検定（1標本）", format: "single",
      help: "成功=1、失敗=0 の2値データを1列に入力します。正規近似（z検定）と正確二項検定の両方を表示します。",
      params: [{ id: "p0", label: "基準値 p0", type: "number", value: 0.5, step: 0.05 }].concat(ALT),
      sample: "1\n1\n0\n1\n0\n1\n1\n1\n0\n1\n1\n0\n1\n1\n1\n0\n1\n0\n1\n1",
      run: function (d, p) { return S.proportionTest(d.values, parseFloat(p.p0), p.alternative); } },
    { id: "propdiff", cat: "推定・検定", name: "母比率の差の推定・検定（2標本）", format: "twoCols",
      help: "2列とも成功=1、失敗=0 の2値データ。Wald信頼区間とプールしたz検定を表示します。",
      params: CONF,
      sample: "1\t1\n1\t0\n0\t0\n1\t1\n0\t0\n1\t0\n1\t1\n1\t0\n0\t1\n1\t0\n1\t1\n0\t0\n1\t1\n1\t0\n1\t0",
      run: function (d, p) { return S.proportionDiff(d.colA, d.colB, parseFloat(p.conf)); } },
    { id: "kendall", cat: "基本統計", name: "ケンドールの順位相関行列（tau-b）", format: "multiCols",
      help: "列=変数、行=観測。tau-b と正規近似のp値を表示します。",
      run: function (d) { return S.kendallMatrix(d.cols, d.labels); } },
    { id: "shapiro", cat: "基本統計", name: "正規性の検定（Shapiro-Wilk）", format: "single",
      help: "1列のデータ（3〜5000件）。Royston AS R94 近似で計算します。",
      run: function (d) { return S.shapiroWilk(d.values); } },

    { id: "kruskal", cat: "ノンパラメトリック検定", name: "クラスカル=ウォリス検定", format: "groups",
      help: "列=群、行=観測（3群以上）。タイ補正つきH統計量を表示します。",
      run: function (d) { return S.kruskalWallis(d.groups); } },
    { id: "friedman", cat: "ノンパラメトリック検定", name: "フリードマン検定", format: "multiCols",
      help: "列=条件、行=ブロック（対応のある繰り返し測定）。",
      run: function (d) { return S.friedmanTest(d.cols); } },
    { id: "cochranq", cat: "ノンパラメトリック検定", name: "コクランのQ検定", format: "multiCols",
      help: "列=条件、行=ブロック。値は 0/1 の2値（対応のある二値データ）。",
      sample: "条件1\t条件2\t条件3\n1\t1\t0\n1\t0\t0\n0\t1\t0\n1\t1\t1\n0\t0\t1\n1\t0\t1\n0\t1\t1\n1\t1\t0",
      run: function (d) { return S.cochranQ(d.cols); } },
    { id: "jt", cat: "ノンパラメトリック検定", name: "ヨンクヒール=タプストラ検定", format: "groups",
      help: "列=群（左から右へ水準が上がる順）。順序対立仮説（単調な傾向）を検定します。",
      sample: "群1\t群2\t群3\n3.2\t4.0\t4.6\n4.1\t4.5\t5.0\n3.8\t4.2\t4.8\n4.0\t4.8\t5.3",
      run: function (d) { return S.jonckheereTerpstra(d.groups); } },
    { id: "mediantest", cat: "ノンパラメトリック検定", name: "中央値検定（Mood）", format: "groups",
      help: "列=群。全データの中央値より上/下の度数でカイ二乗検定します。",
      run: function (d) { return S.medianTest(d.groups); } },
    { id: "bm", cat: "ノンパラメトリック検定", name: "ブルンナー=ムンツェル検定", format: "twoCols",
      help: "2群の確率的優劣 P(X<Y) を検定します（順序尺度・タイが多いデータにも使えます）。",
      run: function (d) { return S.brunnerMunzel(d.colA, d.colB); } },
    { id: "ks2", cat: "ノンパラメトリック検定", name: "2標本コルモゴロフ=スミルノフ検定", format: "twoCols",
      help: "2群の分布の差を検定します（漸近法）。",
      run: function (d) { return S.ksTwoSample(d.colA, d.colB); } },

    { id: "resid", cat: "集計表", name: "残差分析（調整済み残差）", format: "matrix",
      help: "分割表（行×列の度数）。独立性のカイ二乗検定と調整済み残差を表示します。",
      sample: "32\t28\t40\n45\t38\t30\n25\t30\t35",
      run: function (d) { return S.residualAnalysis(d.matrix); } },
    { id: "riskodds", cat: "集計表", name: "リスク比・オッズ比（2×2表）", format: "matrix",
      help: "2×2表（行=曝露あり/なし、列=イベントあり/なし）。対数法の信頼区間付き。",
      sample: "12\t5\n3\t14",
      run: function (d) { return S.riskOdds(d.matrix); } },
    { id: "catrend", cat: "集計表", name: "コクラン=アーミテージ傾向検定", format: "matrix",
      help: "1行目=成功数、2行目=失敗数、列=用量群（左から右へ順序）。スコアは 1,2,3,… を使います。",
      sample: "10\t15\t20\t18\n40\t35\t30\t32",
      run: function (d) { return S.cochranArmitage(d.matrix); } },
    { id: "mh", cat: "集計表", name: "マンテル=ヘンツェル検定", format: "matrix",
      help: "層ごとの2×2表を縦に並べます（2行で1層: 1行目=曝露あり[イベントあり,なし]、2行目=曝露なし）。",
      sample: "8\t2\n3\t9\n5\t5\n4\t6\n10\t4\n6\t8",
      run: function (d) {
        var tables = [], i;
        for (i = 0; i + 1 < d.matrix.length; i += 2) tables.push([d.matrix[i], d.matrix[i + 1]]);
        if (d.matrix.length % 2 !== 0 || !tables.length) throw new Error("2×2表が2行ずつ必要です");
        return S.mantelHaenszel(tables);
      } },
    { id: "mcnemar", cat: "集計表", name: "マクネマー検定", format: "matrix",
      help: "対応のある2×2表 [[両方あり, 前のみ], [後のみ, 両方なし]] の度数。",
      sample: "25\t9\n4\t18",
      run: function (d) { return S.mcnemarTest(d.matrix); } },
    { id: "kappa", cat: "集計表", name: "カッパ係数（Cohen）", format: "matrix",
      help: "正方表（行=評価者Aのカテゴリ、列=評価者Bのカテゴリ）の度数。重みなしカッパを表示します。",
      sample: "32\t28\t40\n45\t38\t30\n25\t30\t35",
      run: function (d) { return S.cohenKappa(d.matrix); } },

    { id: "factor", cat: "多変量解析", name: "因子分析（主成分法・バリマックス）", format: "multiCols",
      help: "列=変数、行=観測。主成分法で抽出し、Kaiser正規化つきバリマックス回転をかけます。",
      params: [{ id: "nFactors", label: "因子数", type: "number", value: 2, step: 1 }],
      sample: "A\tB\tC\tD\n10.2\t22.5\t5.1\t3.1\n11.5\t24.1\t4.8\t3.4\n10.8\t23.0\t5.5\t3.2\n12.1\t25.2\t4.9\t3.6\n11.0\t23.8\t5.8\t3.3\n10.5\t22.9\t5.0\t3.0\n11.8\t24.6\t5.3\t3.5\n12.4\t25.5\t5.9\t3.7\n10.9\t23.3\t4.7\t3.2\n11.3\t24.0\t5.4\t3.4\n11.9\t24.8\t5.2\t3.5\n10.6\t23.1\t5.6\t3.1\n12.2\t25.8\t4.8\t3.6\n11.4\t24.2\t5.3\t3.3",
      run: function (d, p) { return S.factorAnalysis(d.cols, d.labels, { nFactors: parseInt(p.nFactors, 10) || 2 }); } },
    { id: "lda", cat: "多変量解析", name: "線形判別分析", format: "regression",
      help: "1列目=クラス（数値ラベル）、2列目以降=説明変数。プールした分散共分散による線形判別です。",
      sample: "class\tx1\tx2\n1\t9.8\t19.5\n1\t10.5\t21.2\n1\t9.2\t18.7\n1\t10.9\t20.4\n2\t13.8\t27.1\n2\t14.5\t26.3\n2\t13.1\t28.0\n2\t14.2\t26.8\n3\t18.9\t21.8\n3\t19.4\t22.5\n3\t18.2\t20.9\n3\t19.8\t22.1",
      run: function (d) { return S.ldaAnalysis(d.y, d.xCols); } },
    { id: "mnlogit", cat: "多変量解析", name: "多項ロジスティック回帰", format: "regression",
      help: "1列目=目的変数（3カテゴリ以上の数値ラベル、最小カテゴリが基準）、2列目以降=説明変数。",
      sample: "y\tx1\tx2\n1\t18.429\t21.44\n0\t11.353\t24.665\n2\t21.886\t32.488\n1\t15.738\t21.264\n1\t16.674\t23.91\n1\t12.195\t31.81\n0\t13.777\t32.745\n0\t19.026\t32.2\n1\t21.916\t21.671\n0\t21.949\t30.249\n1\t18.49\t25.668\n1\t14.56\t31.012\n0\t25.117\t33.532\n1\t13.943\t27.335\n1\t19.54\t21.223\n0\t14.995\t20.822\n1\t25.509\t29.923\n1\t15.558\t20.712\n2\t21.625\t28.151\n1\t24.854\t21.984\n1\t20.476\t32.675\n0\t17.009\t27.713\n1\t19.584\t23.278\n0\t23.236\t32.153\n0\t12.752\t27.69\n1\t10.727\t25.542\n1\t12.64\t30.773\n0\t18.867\t26.779\n2\t25.626\t25.516\n0\t23.169\t31.606\n2\t23.312\t25.642\n1\t16.935\t29.39\n1\t10.344\t29.85\n2\t16.002\t20.983\n1\t15.11\t21.373\n1\t16.821\t24.684",
      run: function (d) { return S.multinomialLogit(d.y, d.xCols, d.labels); } },
    { id: "orderedlogit", cat: "多変量解析", name: "順序ロジスティック回帰", format: "regression",
      help: "1列目=目的変数（順序カテゴリの数値）、2列目以降=説明変数。比例オッズモデルです。",
      sample: "y\tx1\n3\t12.646\n1\t10.053\n1\t11.127\n1\t14.848\n1\t19.359\n1\t10.256\n2\t24.589\n3\t24.894\n1\t18.236\n3\t20.829\n1\t20.372\n1\t19.522\n1\t18.52\n1\t17.763\n2\t13.937\n2\t22.67\n3\t23.441\n1\t21.359\n1\t10.379\n1\t13.802\n1\t19.335\n3\t21.375\n3\t18.956\n3\t15.776\n1\t18.84\n1\t15.778\n2\t18.926\n1\t14.253\n2\t20.661\n2\t24.868",
      run: function (d) { return S.orderedLogit(d.y, d.xCols, d.labels); } },
    { id: "cancorr", cat: "多変量解析", name: "正準相関分析", format: "multiCols",
      help: "先頭の指定列数がX群、残りがY群です。標準化した係数を表示します。",
      params: [{ id: "xCount", label: "X群の変数の数（先頭から）", type: "number", value: 2, step: 1 }],
      run: function (d, p) { return S.canonicalCorrelation(d.cols, d.labels, parseInt(p.xCount, 10) || 2); } },
    { id: "quant1", cat: "多変量解析", name: "数量化1類（カテゴリカル回帰）", format: "catCols",
      help: "1列目=目的変数（数値）、2列目以降=アイテム（カテゴリの文字列）。各アイテムの先頭水準が基準です。",
      sample: "y\titem1\titem2\n52\tA\tX\n55\tA\tY\n49\tB\tX\n61\tB\tY\n58\tC\tX\n54\tC\tY\n63\tA\tX\n57\tB\tY\n60\tC\tX\n53\tA\tY\n59\tB\tX\n56\tC\tY",
      run: function (d) { return S.quantification1(d.y, d.items, d.labels); } },
    { id: "mixed", cat: "多変量解析", name: "線形混合モデル（ランダム切片）", format: "mixed",
      help: "1列目=群、2列目=目的変数、3列目以降=説明変数。ランダム切片モデルを最尤法（EM）で推定します。",
      sample: "group\ty\tx\n1\t12.3\t1\n1\t14.1\t2\n1\t16.2\t3\n1\t17.8\t4\n2\t13.5\t1\n2\t15.2\t2\n2\t17.1\t3\n2\t19.0\t4\n3\t11.2\t1\n3\t13.0\t2\n3\t15.1\t3\n3\t16.9\t4\n4\t14.8\t1\n4\t16.5\t2\n4\t18.3\t3\n4\t20.1\t4\n5\t12.9\t1\n5\t14.6\t2\n5\t16.8\t3\n5\t18.2\t4\n6\t13.9\t1\n6\t15.8\t2\n6\t17.5\t3\n6\t19.4\t4",
      run: function (d) { return S.mixedModel(d.group, d.y, d.xCols, d.labels); } },
    { id: "mds", cat: "多変量解析", name: "多次元尺度法（古典的MDS）", format: "multiCols",
      help: "列=変数、行=観測。ユークリッド距離を古典的MDSで低次元に配置します（距離は生データの単位で計算します）。",
      params: [{ id: "nDims", label: "次元数", type: "number", value: 2, step: 1 }],
      run: function (d, p) { return S.classicalMDS(d.cols, d.labels, { nDims: parseInt(p.nDims, 10) || 2 }); } },
    { id: "psm", cat: "多変量解析", name: "傾向スコアマッチング", format: "psm",
      help: "1列目=処置（0/1）、2列目=結果変数、3列目以降=共変量。最近傍1:1マッチングでATTとバランス（SMD）を表示します。",
      params: [{ id: "caliper", label: "キャリパー（×SD(logit PS)、0=無制限）", type: "number", value: 0.2, step: 0.05 }],
      sample: "treat\toutcome\tage\tscore\n0\t10.051\t27.183\t3.006\n0\t9.113\t26.301\t4.359\n1\t13.598\t33.607\t3.943\n0\t7.74\t29.65\t3.494\n0\t10.384\t32.418\t3.239\n1\t13.579\t31.944\t4.335\n0\t7.327\t25.747\t3.304\n0\t8.641\t26.702\t4.054\n0\t7.137\t30.995\t4.25\n0\t9.528\t36.37\t4.213\n0\t7.203\t25.132\t3.903\n1\t11.299\t36.417\t4.515\n1\t9.789\t28.468\t3.941\n0\t8.281\t35.494\t3.644\n0\t8.269\t37.264\t3.174\n1\t12.84\t37.011\t4.018\n1\t14.194\t38.118\t3.708\n1\t10.216\t30.989\t4.501\n0\t7.918\t27.99\t4.126\n1\t8.931\t23.639\t4.507\n0\t8.682\t27.982\t4.135\n1\t11.086\t22.664\t4.053\n1\t10.21\t25.676\t4.05\n0\t9.852\t29.515\t4.282",
      run: function (d, p) { return S.propensityMatching(d.treat, d.outcome, d.xCols, d.labels, parseFloat(p.caliper)); } },

    { id: "km", cat: "生存分析", name: "カプラン=マイヤー推定", format: "twoCols",
      help: "1列目=生存時間、2列目=イベント（1=イベント発生、0=打ち切り）。Greenwood信頼区間と中央生存時間を表示します。",
      sample: "5\t1\n8\t1\n12\t0\n3\t1\n20\t1\n7\t0\n15\t1\n9\t1\n25\t0\n4\t0\n11\t1\n18\t1\n6\t0\n30\t1\n14\t1",
      run: function (d) { return S.kaplanMeier(d.colA, d.colB); } },
    { id: "logrank", cat: "生存分析", name: "ログランク検定", format: "multiCols",
      help: "1列目=生存時間、2列目=イベント（1=発生、0=打ち切り）、3列目=群（0/1）。",
      sample: "time\tevent\tgroup\n5\t1\t0\n8\t1\t0\n12\t0\t0\n3\t1\t0\n20\t1\t0\n7\t0\t0\n15\t1\t0\n9\t1\t1\n25\t0\t1\n4\t0\t1\n11\t1\t1\n18\t1\t1\n6\t0\t1\n30\t1\t1\n14\t1\t1",
      run: function (d) { return S.logrankTest(d.cols[0], d.cols[1], d.cols[2]); } },
    { id: "cox", cat: "生存分析", name: "Cox比例ハザード回帰", format: "multiCols",
      help: "1列目=生存時間、2列目=イベント（1=発生、0=打ち切り）、3列目以降=共変量。同点はBreslow近似です。",
      sample: "time\tevent\tx1\tx2\n5\t1\t2.1\t0\n8\t1\t2.5\t1\n12\t0\t3.0\t1\n3\t1\t1.8\t0\n20\t1\t3.3\t1\n7\t0\t2.2\t0\n15\t1\t2.9\t1\n9\t1\t2.4\t1\n25\t0\t3.6\t0\n4\t0\t1.9\t0\n11\t1\t2.7\t1\n18\t1\t3.1\t0\n6\t0\t2.0\t1\n30\t1\t3.8\t1\n14\t1\t2.6\t0",
      run: function (d) { return S.coxRegression(d.cols[0], d.cols[1], d.cols.slice(2), d.labels ? d.labels.slice(2) : null); } },

    { id: "ma", cat: "時系列", name: "移動平均", format: "single",
      help: "1列の時系列。後方移動平均（直近の窓幅ぶんの平均）を表示します。",
      params: [{ id: "window", label: "窓幅", type: "number", value: 3, step: 1 }],
      run: function (d, p) { return S.movingAverage(d.values, parseInt(p.window, 10) || 3); } },
    { id: "expsmooth", cat: "時系列", name: "指数平滑（SES / Holt）", format: "single",
      help: "1列の時系列。Holt-Winters（季節型）は未対応です。",
      params: [{ id: "model", label: "モデル", type: "select", value: "ses",
        options: [["ses", "単純指数平滑（SES）"], ["holt", "Holt法（傾向）"]] }],
      run: function (d, p) { return S.expSmoothing(d.values, { model: p.model }); } },
    { id: "acfpacf", cat: "時系列", name: "自己相関（ACF・PACF）", format: "single",
      help: "1列の時系列。PACFは調整済みYule-Walker推定です。",
      params: [{ id: "nlags", label: "ラグ数", type: "number", value: 10, step: 1 }],
      run: function (d, p) { return S.acfPacf(d.values, parseInt(p.nlags, 10) || 10); } },
    { id: "adf", cat: "時系列", name: "単位根検定（ADF）", format: "single",
      help: "1列の時系列。定数項あり・固定ラグで検定します。p値は近似です（結果の注記参照）。",
      params: [{ id: "maxlag", label: "ラグ数", type: "number", value: 1, step: 1 }],
      run: function (d, p) { return S.adfTest(d.values, parseInt(p.maxlag, 10)); } },
    { id: "curvefit", cat: "回帰・管理図", name: "曲線のあてはめ", format: "twoCols",
      help: "1列目=x、2列目=y。線形化して回帰で推定します（多項式は指定次数）。",
      params: [
        { id: "type", label: "関数形", type: "select", value: "exponential",
          options: [["exponential", "指数 y=a·e^{bx}"], ["logarithmic", "対数 y=a+b·ln(x)"],
                    ["power", "べき乗 y=a·x^b"], ["polynomial", "多項式"]] },
        { id: "degree", label: "多項式の次数（多項式のとき）", type: "number", value: 2, step: 1 }],
      run: function (d, p) { return S.curveFit(d.colA, d.colB, p.type, parseInt(p.degree, 10) || 2); } },
    { id: "roc", cat: "その他", name: "ROC曲線", format: "twoCols",
      help: "1列目=スコア（大きいほど陽性らしい）、2列目=真のラベル（1=陽性、0=陰性）。AUCとYouden指数を表示します。",
      sample: "0.92\t1\n0.81\t1\n0.74\t1\n0.43\t0\n0.66\t1\n0.31\t0\n0.87\t1\n0.22\t0\n0.55\t0\n0.12\t0\n0.71\t1\n0.48\t0",
      run: function (d) { return S.rocCurve(d.colA, d.colB); } },
    { id: "oa", cat: "その他", name: "直交配列表", format: "none",
      help: "標準の直交配列表を生成し、全列ペアの直交性を検証して表示します。データ入力は不要です。",
      params: [
        { id: "table", label: "配列表", type: "select", value: "L8",
          options: [["L4", "L4 (2^3)"], ["L8", "L8 (2^7)"], ["L9", "L9 (3^4)"], ["L12", "L12 (2^11)"],
                    ["L16", "L16 (2^15)"], ["L18", "L18 (2^1×3^7)"], ["L27", "L27 (3^13)"]] },
        { id: "nFactors", label: "因子数（空欄=全列）", type: "number", value: "", step: 1 }],
      sample: "データ入力は不要です",
      run: function (d, p) {
        var nf = parseInt(p.nFactors, 10);
        return S.orthogonalArray(p.table, isNaN(nf) ? undefined : nf);
      } },
    { id: "samplesize", cat: "その他", name: "サンプルサイズ計算", format: "none",
      help: "正規近似（z）に基づく必要標本数です。データ入力は不要で、パラメータだけで計算します。",
      params: [
        { id: "type", label: "計算種別", type: "select", value: "meanEst",
          options: [["meanEst", "母平均の推定精度"], ["propEst", "母比率の推定精度"],
                    ["meanTest1", "1標本の平均の検定"], ["meanTest2", "2標本の平均の差の検定（1群あたり）"],
                    ["corr", "相関の検定"]] },
        { id: "sigma", label: "σ（母平均の推定のとき）", type: "number", value: 5, step: 0.5 },
        { id: "margin", label: "許容誤差（推定のとき）", type: "number", value: 1, step: 0.1 },
        { id: "p", label: "母比率の想定値（母比率の推定のとき）", type: "number", value: 0.5, step: 0.05 },
        { id: "effect", label: "効果量 d（検定のとき）／相関係数 r（相関のとき）", type: "number", value: 0.5, step: 0.05 },
        { id: "alpha", label: "有意水準 α", type: "number", value: 0.05, step: 0.01 },
        { id: "power", label: "検出力（検定のとき）", type: "number", value: 0.8, step: 0.05 }],
      sample: "データ入力は不要です",
      run: function (d, p) {
        return S.sampleSizeCalc({ type: p.type, sigma: parseFloat(p.sigma), margin: parseFloat(p.margin),
          p: parseFloat(p.p), effect: parseFloat(p.effect), alpha: parseFloat(p.alpha), power: parseFloat(p.power) });
      } }
  ];

  /* ---------- データ解析（グリッド → 手法ごとの入力） ---------- */
  function isNumCell(v) {
    if (v === null || v === undefined || v === "") return false;
    return isFinite(parseFloat(String(v).replace(/,/g, "")));
  }
  function numCell(v) { return parseFloat(String(v).replace(/,/g, "")); }

  function parseText(text) {
    var lines = text.replace(/\r\n?/g, "\n").split("\n");
    var grid = [];
    lines.forEach(function (line) {
      if (line.trim() === "") return;
      var cells = line.split(/[\t,;]/).map(function (c) { return c.trim(); });
      grid.push(cells);
    });
    return grid;
  }
  // 先頭行が見出し（非数値を含む）かどうか
  function splitHeader(grid) {
    if (grid.length < 2) return { labels: null, body: grid };
    var first = grid[0];
    var nonNum = first.some(function (c) { return c !== "" && !isNumCell(c); });
    if (nonNum) {
      return { labels: first.map(function (c, i) { return c || ("列" + (i + 1)); }), body: grid.slice(1) };
    }
    return { labels: null, body: grid };
  }
  function columnsOf(body) {
    var ncol = 0;
    body.forEach(function (r) { ncol = Math.max(ncol, r.length); });
    var cols = [], j, i;
    for (j = 0; j < ncol; j++) {
      var col = [];
      for (i = 0; i < body.length; i++) {
        var v = body[i][j];
        if (isNumCell(v)) col.push(numCell(v));
      }
      cols.push(col);
    }
    return cols;
  }
  function numericMatrix(grid) {
    // 見出し行・見出し列（数値が半分未満）を落として数値行列にする
    var g = grid.map(function (r) { return r.slice(); });
    function rowNumRatio(r) {
      var n = 0;
      r.forEach(function (c) { if (isNumCell(c)) n++; });
      return r.length ? n / r.length : 0;
    }
    if (g.length > 1 && rowNumRatio(g[0]) < 0.5) g = g.slice(1);
    if (g.length && g[0].length > 1) {
      var colRatio = 0;
      g.forEach(function (r) { if (isNumCell(r[0])) colRatio++; });
      if (colRatio / g.length < 0.5) g = g.map(function (r) { return r.slice(1); });
    }
    return g.map(function (r) {
      return r.filter(function (c) { return c !== ""; }).map(function (c) {
        if (!isNumCell(c)) throw new Error("数値でないセルがあります: " + c);
        return numCell(c);
      });
    });
  }

  function buildInput(format, grid) {
    var sh, cols;
    switch (format) {
      case "single": {
        var vals = [];
        grid.forEach(function (r) { r.forEach(function (c) { if (isNumCell(c)) vals.push(numCell(c)); }); });
        if (!vals.length) throw new Error("数値データが見つかりません");
        return { values: vals };
      }
      case "twoCols": {
        sh = splitHeader(grid); cols = columnsOf(sh.body);
        if (cols.length < 2) throw new Error("2列のデータが必要です");
        return { colA: cols[0], colB: cols[1] };
      }
      case "multiCols": {
        sh = splitHeader(grid); cols = columnsOf(sh.body);
        if (cols.length < 2) throw new Error("2列以上のデータが必要です");
        return { cols: cols, labels: sh.labels };
      }
      case "groups": {
        sh = splitHeader(grid); cols = columnsOf(sh.body);
        if (cols.length < 2) throw new Error("2列（2群）以上のデータが必要です");
        return { groups: cols, labels: sh.labels };
      }
      case "matrix":
        return { matrix: numericMatrix(grid) };
      case "gof": {
        sh = splitHeader(grid); cols = columnsOf(sh.body);
        if (!cols.length) throw new Error("観測度数の列が必要です");
        return { observed: cols[0], probs: cols.length >= 2 ? cols[1] : null };
      }
      case "regression": {
        sh = splitHeader(grid); cols = columnsOf(sh.body);
        if (cols.length < 2) throw new Error("目的変数と説明変数で2列以上必要です");
        var labels = sh.labels ? sh.labels.slice(1) : null;
        return { y: cols[0], xCols: cols.slice(1), labels: labels };
      }
      case "catCols": {
        sh = splitHeader(grid);
        if (sh.body.length < 2 || sh.body[0].length < 2) throw new Error("目的変数と1つ以上のカテゴリ列が必要です");
        var yv = [];
        sh.body.forEach(function (r) {
          if (!isNumCell(r[0])) throw new Error("1列目（目的変数）は数値にしてください");
          yv.push(numCell(r[0]));
        });
        var items = [], jj;
        for (jj = 1; jj < sh.body[0].length; jj++) {
          items.push(sh.body.map(function (r) { return r[jj] === undefined ? "" : String(r[jj]); }));
        }
        return { y: yv, items: items, labels: sh.labels ? sh.labels.slice(1) : null };
      }
      case "mixed": {
        sh = splitHeader(grid); cols = columnsOf(sh.body);
        if (cols.length < 3) throw new Error("群・目的変数・説明変数で3列以上必要です");
        var idMap = {}, gid = 0;
        var groupsRaw = sh.body.map(function (r) {
          var key = String(r[0]);
          if (!(key in idMap)) idMap[key] = ++gid;
          return idMap[key];
        });
        return { group: groupsRaw, y: cols[1], xCols: cols.slice(2),
          labels: sh.labels ? sh.labels.slice(2) : null };
      }
      case "psm": {
        sh = splitHeader(grid); cols = columnsOf(sh.body);
        if (cols.length < 3) throw new Error("処置・結果・共変量で3列以上必要です");
        return { treat: cols[0], outcome: cols[1], xCols: cols.slice(2),
          labels: sh.labels ? sh.labels.slice(2) : null };
      }
      case "none":
        return {};
      case "cellsDB": {
        var aLevels = [], bLevels = [], cellMap = {};
        grid.forEach(function (r, ri) {
          if (r.length < 3) return;
          if (ri === 0 && !isNumCell(r[2])) return; // 見出し行
          var a = String(r[0]), b = String(r[1]);
          if (!isNumCell(r[2])) return;
          if (aLevels.indexOf(a) < 0) aLevels.push(a);
          if (bLevels.indexOf(b) < 0) bLevels.push(b);
          var key = a + "||" + b;
          if (!cellMap[key]) cellMap[key] = [];
          cellMap[key].push(numCell(r[2]));
        });
        if (aLevels.length < 2 || bLevels.length < 2) throw new Error("因子A・因子Bとも2水準以上必要です");
        var cells = aLevels.map(function (a) {
          return bLevels.map(function (b) {
            var v = cellMap[a + "||" + b];
            if (!v) throw new Error("セル（" + a + " × " + b + "）のデータがありません");
            return v;
          });
        });
        return { cells: cells };
      }
    }
    throw new Error("未対応のデータ形式です");
  }

  /* ---------- 数値の表示整形 ---------- */
  function fmt(v) {
    if (typeof v === "string") return v;
    if (v === null || v === undefined || v === "") return "";
    if (typeof v !== "number") return String(v);
    if (!isFinite(v)) return String(v);
    if (Number.isInteger(v) && Math.abs(v) < 1e15) return String(v);
    var av = Math.abs(v);
    if (av !== 0 && (av >= 1e6 || av < 1e-4)) return v.toExponential(4);
    return String(parseFloat(v.toPrecision(6)));
  }

  /* ---------- グラフ描画（SVG、画面表示のみ） ---------- */
  function buildChartSvg(ch) {
    var W = 520, H = 300, L = 48, R = 12, T = 14, B = 32;
    var iw = W - L - R, ih = H - T - B;
    function esc(s) { return String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;"); }
    function lin(min, max) {
      if (min === max) { min -= 1; max += 1; }
      var pad = (max - min) * 0.05; min -= pad; max += pad;
      return function (v) { return (v - min) / (max - min); };
    }
    var out = ['<svg width="' + W + '" height="' + H + '" xmlns="http://www.w3.org/2000/svg" style="background:#fff;border:1px solid #ccc">'];
    function axis(xmin, xmax, ymin, ymax) {
      out.push('<line x1="' + L + '" y1="' + (T + ih) + '" x2="' + (L + iw) + '" y2="' + (T + ih) + '" stroke="#888"/>');
      out.push('<line x1="' + L + '" y1="' + T + '" x2="' + L + '" y2="' + (T + ih) + '" stroke="#888"/>');
      var i, v;
      for (i = 0; i <= 4; i++) {
        v = ymin + (ymax - ymin) * i / 4;
        var y = T + ih - (v - ymin) / (ymax - ymin) * ih;
        out.push('<text x="' + (L - 4) + '" y="' + (y + 3) + '" font-size="9" text-anchor="end" fill="#555">' + esc(fmt(v)) + '</text>');
        v = xmin + (xmax - xmin) * i / 4;
        var x = L + (v - xmin) / (xmax - xmin) * iw;
        out.push('<text x="' + x + '" y="' + (T + ih + 14) + '" font-size="9" text-anchor="middle" fill="#555">' + esc(fmt(v)) + '</text>');
      }
    }
    function pts(arr) { return arr.map(function (p) { return p[0].toFixed(1) + "," + p[1].toFixed(1); }).join(" "); }
    var i, j;
    if (ch.type === "histogram" || ch.type === "scree") {
      var vals = ch.type === "histogram" ? ch.counts : ch.values;
      var mx = Math.max.apply(null, vals.concat([1]));
      var ymin = 0, ymax = mx;
      var xmin = ch.type === "histogram" ? ch.start : 0;
      var xmax = ch.type === "histogram" ? ch.start + ch.width * vals.length : vals.length;
      axis(xmin, xmax, ymin, ymax);
      var bw = iw / vals.length;
      for (i = 0; i < vals.length; i++) {
        var bh = vals[i] / mx * ih;
        out.push('<rect x="' + (L + i * bw + 1) + '" y="' + (T + ih - bh) + '" width="' + (bw - 2) + '" height="' + bh + '" fill="#5b8def"/>');
      }
    } else if (ch.type === "control" || ch.type === "controlVar") {
      var all = ch.series.slice();
      function pushLim(v) { if (typeof v === "number") all.push(v); else if (v) v.forEach(function (x) { all.push(x); }); }
      pushLim(ch.ucl); pushLim(ch.lcl); all.push(ch.center);
      var lo = Math.min.apply(null, all), hi2 = Math.max.apply(null, all);
      var sy = lin(lo, hi2);
      axis(1, ch.series.length, lo - (hi2 - lo) * 0.1 - 1e-9, hi2 + (hi2 - lo) * 0.1 + 1e-9);
      function yPix(v) { return T + ih - sy(v) * ih; }
      function hline(v, color, dash) {
        if (typeof v === "number") {
          out.push('<line x1="' + L + '" y1="' + yPix(v) + '" x2="' + (L + iw) + '" y2="' + yPix(v) + '" stroke="' + color + '"' + (dash ? ' stroke-dasharray="5,3"' : "") + '/>');
        } else if (v) {
          var pp = v.map(function (vv, ii) { return [L + iw * (ch.series.length === 1 ? 0 : ii / (ch.series.length - 1)), yPix(vv)]; });
          out.push('<polyline fill="none" stroke="' + color + '" stroke-dasharray="5,3" points="' + pts(pp) + '"/>');
        }
      }
      hline(ch.ucl, "#dc2626", true); hline(ch.lcl, "#dc2626", true); hline(ch.center, "#16a34a", true);
      var pp2 = ch.series.map(function (vv, ii) { return [L + iw * (ch.series.length === 1 ? 0 : ii / (ch.series.length - 1)), yPix(vv)]; });
      out.push('<polyline fill="none" stroke="#2563eb" stroke-width="1.5" points="' + pts(pp2) + '"/>');
      pp2.forEach(function (p) { out.push('<circle cx="' + p[0] + '" cy="' + p[1] + '" r="2.5" fill="#2563eb"/>'); });
    } else if (ch.type === "step") {
      axis(0, Math.max.apply(null, ch.times), 0, 1);
      var sxT = function (v) { return L + v / Math.max.apply(null, ch.times) * iw; };
      var syS = function (v) { return T + ih - v * ih; };
      var d = "M" + sxT(0).toFixed(1) + "," + syS(1).toFixed(1);
      for (i = 0; i < ch.times.length; i++) {
        d += " L" + sxT(ch.times[i]).toFixed(1) + "," + syS(i === 0 ? 1 : ch.values[i - 1]).toFixed(1);
        d += " L" + sxT(ch.times[i]).toFixed(1) + "," + syS(ch.values[i]).toFixed(1);
      }
      out.push('<path d="' + d + '" fill="none" stroke="#2563eb" stroke-width="1.5"/>');
    } else if (ch.type === "roc") {
      axis(0, 1, 0, 1);
      out.push('<line x1="' + L + '" y1="' + (T + ih) + '" x2="' + (L + iw) + '" y2="' + T + '" stroke="#999" stroke-dasharray="4,3"/>');
      var pr = ch.fpr.map(function (f, ii) { return [L + f * iw, T + ih - ch.tpr[ii] * ih]; });
      out.push('<polyline fill="none" stroke="#2563eb" stroke-width="1.5" points="' + pts(pr) + '"/>');
    } else if (ch.type === "timeseries") {
      var av = ch.values.slice();
      (ch.fitted || []).forEach(function (v) { if (v !== null && v !== undefined) av.push(v); });
      var lo3 = Math.min.apply(null, av), hi3 = Math.max.apply(null, av);
      var sy3 = lin(lo3, hi3);
      axis(1, ch.values.length, lo3, hi3);
      function xPix(idx) { return L + iw * (ch.values.length === 1 ? 0 : idx / (ch.values.length - 1)); }
      function yPix3(v) { return T + ih - sy3(v) * ih; }
      var pv = ch.values.map(function (v, ii) { return [xPix(ii), yPix3(v)]; });
      out.push('<polyline fill="none" stroke="#2563eb" stroke-width="1.5" points="' + pts(pv) + '"/>');
      if (ch.fitted) {
        var seg = [];
        ch.fitted.forEach(function (v, ii) {
          if (v === null || v === undefined) { if (seg.length) { out.push('<polyline fill="none" stroke="#dc2626" stroke-width="1.2" points="' + pts(seg) + '"/>'); seg = []; } return; }
          seg.push([xPix(ii), yPix3(v)]);
        });
        if (seg.length) out.push('<polyline fill="none" stroke="#dc2626" stroke-width="1.2" points="' + pts(seg) + '"/>');
      }
    } else if (ch.type === "scatter") {
      var xs = ch.points.map(function (p) { return p[0]; }), ys = ch.points.map(function (p) { return p[1]; });
      var xlo = Math.min.apply(null, xs), xhi = Math.max.apply(null, xs);
      var ylo = Math.min.apply(null, ys), yhi = Math.max.apply(null, ys);
      var sxS = lin(xlo, xhi), syY = lin(ylo, yhi);
      axis(xlo, xhi, ylo, yhi);
      ch.points.forEach(function (p) {
        out.push('<circle cx="' + (L + sxS(p[0]) * iw) + '" cy="' + (T + ih - syY(p[1]) * ih) + '" r="3" fill="#2563eb" fill-opacity="0.7"/>');
      });
      if (ch.line) {
        out.push('<line x1="' + (L + sxS(ch.line[0][0]) * iw) + '" y1="' + (T + ih - syY(ch.line[0][1]) * ih) +
          '" x2="' + (L + sxS(ch.line[1][0]) * iw) + '" y2="' + (T + ih - syY(ch.line[1][1]) * ih) + '" stroke="#dc2626" stroke-width="1.5"/>');
      }
    }
    out.push("</svg>");
    return out.join("");
  }

  /* ---------- 結果レンダリング ---------- */
  function renderResult(res) {
    lastResult = res;
    document.getElementById("resultTitle").textContent = res.title;
    var body = document.getElementById("resultBody");
    body.innerHTML = "";
    res.display.forEach(function (block) {
      var cap = document.createElement("p");
      cap.className = "caption";
      cap.textContent = block.caption || "";
      body.appendChild(cap);
      var table = document.createElement("table");
      var thead = document.createElement("thead");
      var trh = document.createElement("tr");
      block.headers.forEach(function (h) {
        var th = document.createElement("th");
        th.textContent = h;
        trh.appendChild(th);
      });
      thead.appendChild(trh);
      table.appendChild(thead);
      var tbody = document.createElement("tbody");
      block.rows.forEach(function (row) {
        var tr = document.createElement("tr");
        row.forEach(function (cell) {
          var td = document.createElement("td");
          td.textContent = fmt(cell);
          tr.appendChild(td);
        });
        tbody.appendChild(tr);
      });
      table.appendChild(tbody);
      body.appendChild(table);
    });
    if (res.chart) {
      var cap2 = document.createElement("p");
      cap2.className = "caption";
      cap2.textContent = (res.chart.label || "グラフ") + "（画面表示のみ。シートへの書き戻しは表だけです）";
      body.appendChild(cap2);
      var chartDiv = document.createElement("div");
      chartDiv.innerHTML = buildChartSvg(res.chart);
      body.appendChild(chartDiv);
    }
    var notes = document.getElementById("resultNotes");
    notes.textContent = res.notes ? res.notes.join(" ") : "";
    document.getElementById("resultBlock").hidden = false;
  }
  function resultToGrid() {
    if (!lastResult) return [];
    var rows = [[lastResult.title]];
    lastResult.display.forEach(function (block) {
      rows.push([]);
      if (block.caption) rows.push([block.caption]);
      rows.push(block.headers.slice());
      block.rows.forEach(function (r) {
        rows.push(r.map(function (c) { return typeof c === "number" ? fmt(c) : c; }));
      });
    });
    return rows;
  }

  /* ---------- パラメータ UI ---------- */
  function buildParams(method) {
    var box = document.getElementById("params");
    box.innerHTML = "";
    (method.params || []).forEach(function (p) {
      var wrap = document.createElement("div");
      wrap.className = "param";
      var label = document.createElement("label");
      label.textContent = p.label;
      label.htmlFor = "param_" + p.id;
      wrap.appendChild(label);
      var input;
      if (p.type === "select") {
        input = document.createElement("select");
        p.options.forEach(function (o) {
          var opt = document.createElement("option");
          opt.value = o[0]; opt.textContent = o[1];
          input.appendChild(opt);
        });
        input.value = p.value;
      } else if (p.type === "checkbox") {
        input = document.createElement("input");
        input.type = "checkbox";
        input.checked = !!p.value;
      } else {
        input = document.createElement("input");
        input.type = "number";
        if (p.step) input.step = p.step;
        input.value = p.value;
      }
      input.id = "param_" + p.id;
      wrap.appendChild(input);
      box.appendChild(wrap);
    });
  }
  function readParams(method) {
    var out = {};
    (method.params || []).forEach(function (p) {
      var el = document.getElementById("param_" + p.id);
      if (!el) return;
      out[p.id] = p.type === "checkbox" ? el.checked : el.value;
    });
    return out;
  }

  /* ---------- 実行 ---------- */
  function showError(msg) {
    var box = document.getElementById("errorBox");
    box.textContent = msg;
    box.hidden = !msg;
  }
  function currentMethod() {
    var id = document.getElementById("methodSelect").value;
    for (var i = 0; i < METHODS.length; i++) if (METHODS[i].id === id) return METHODS[i];
    return METHODS[0];
  }
  function getGrid() {
    if (excelMode && currentGrid) return currentGrid;
    return parseText(document.getElementById("dataInput").value);
  }
  function run() {
    showError("");
    try {
      var method = currentMethod();
      var grid = getGrid();
      if (!grid.length) throw new Error("データが入力されていません");
      var input = buildInput(method.format, grid);
      var res = method.run(input, readParams(method));
      renderResult(res);
    } catch (e) {
      document.getElementById("resultBlock").hidden = true;
      showError("エラー: " + (e && e.message ? e.message : e));
    }
  }

  /* ---------- サンプルデータ ---------- */
  var SAMPLES = {
    single: "12.4\n11.8\n13.1\n12.0\n12.7\n11.5\n12.9\n12.2\n11.9\n13.4\n12.6\n12.1",
    twoCols: "23.1\t25.2\n22.4\t24.8\n24.0\t26.1\n23.8\t25.5\n22.9\t24.9\n24.5\t26.4\n23.3\t25.0\n22.7\t25.6",
    multiCols: "変数A\t変数B\t変数C\n10.2\t22.5\t5.1\n11.5\t24.1\t4.8\n10.8\t23.0\t5.5\n12.1\t25.2\t4.9\n11.0\t23.8\t5.8\n10.5\t22.9\t5.0\n11.8\t24.6\t5.3\n12.4\t25.5\t5.9\n10.9\t23.3\t4.7\n11.3\t24.0\t5.4",
    groups: "群1\t群2\t群3\n5.1\t6.2\t4.5\n4.8\t5.9\t4.9\n5.5\t6.5\t4.2\n5.0\t6.1\t4.7\n5.3\t\t4.4\n\t\t4.8",
    matrix: "12\t15\t14\t16\n18\t20\t19\t22\n9\t11\t10\t12",
    gof: "18\n22\n20\n16\n24",
    regression: "y\tx1\tx2\n52\t20\t30\n55\t22\t28\n49\t18\t35\n61\t25\t26\n58\t24\t29\n54\t21\t31\n63\t27\t25\n57\t23\t30\n60\t26\t27\n53\t19\t33\n59\t24\t28\n56\t22\t29",
    cellsDB: "A\tB\t値\nA1\tB1\t10.1\nA1\tB1\t10.4\nA1\tB1\t9.8\nA1\tB2\t12.2\nA1\tB2\t12.6\nA1\tB2\t11.9\nA2\tB1\t11.0\nA2\tB1\t11.3\nA2\tB1\t10.7\nA2\tB2\t13.5\nA2\tB2\t13.1\nA2\tB2\t13.8\nA3\tB1\t9.5\nA3\tB1\t9.9\nA3\tB1\t9.2\nA3\tB2\t11.8\nA3\tB2\t12.1\nA3\tB2\t11.5"
  };
  var FORMAT_SAMPLE = {
    single: "single", twoCols: "twoCols", multiCols: "multiCols", groups: "groups",
    matrix: "matrix", gof: "gof", regression: "regression", cellsDB: "cellsDB",
    catCols: "single", mixed: "single", psm: "single", none: "single"
  };

  /* ---------- Excel 連携 ---------- */
  function loadSelection() {
    if (!excelMode) return;
    Excel.run(function (ctx) {
      var range = ctx.workbook.getSelectedRange();
      range.load("values,address,rowCount,columnCount");
      return ctx.sync().then(function () {
        currentGrid = range.values.map(function (row) {
          return row.map(function (v) { return v === null || v === undefined ? "" : String(v); });
        });
        document.getElementById("dataInput").value =
          currentGrid.map(function (r) { return r.join("\t"); }).join("\n");
        document.getElementById("dataInfo").textContent =
          "読み込み済み: " + range.address + "（" + range.rowCount + "行 × " + range.columnCount + "列）";
      });
    }).catch(function (e) {
      showError("選択範囲の読み込みに失敗しました: " + (e.message || e));
    });
  }
  function writeBack() {
    var grid = resultToGrid();
    if (!grid.length) return;
    if (excelMode) {
      var width = Math.max.apply(null, grid.map(function (r) { return r.length; }));
      Excel.run(function (ctx) {
        var sheet = ctx.workbook.worksheets.add("統計結果");
        var range = sheet.getRangeByIndexes(0, 0, grid.length, width);
        var padded = grid.map(function (r) {
          var row = r.slice();
          while (row.length < width) row.push("");
          return row.map(function (c) {
            var num = parseFloat(c);
            return (c !== "" && isFinite(num) && String(num) === String(c)) ? num : c;
          });
        });
        range.values = padded;
        sheet.activate();
        return ctx.sync();
      }).catch(function (e) {
        showError("シートへの書き戻しに失敗しました: " + (e.message || e));
      });
    } else {
      // デモモード: CSV ダウンロード
      var csv = grid.map(function (r) {
        return r.map(function (c) {
          var s = String(c === null || c === undefined ? "" : c);
          return /[",\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
        }).join(",");
      }).join("\r\n");
      var blob = new Blob(["\uFEFF" + csv], { type: "text/csv;charset=utf-8" });
      var a = document.createElement("a");
      a.href = URL.createObjectURL(blob);
      a.download = "result.csv";
      a.click();
      URL.revokeObjectURL(a.href);
    }
  }

  /* ---------- 初期化 ---------- */
  function init() {
    var sel = document.getElementById("methodSelect");
    var cats = {};
    METHODS.forEach(function (m) {
      if (!cats[m.cat]) {
        cats[m.cat] = document.createElement("optgroup");
        cats[m.cat].label = m.cat;
        sel.appendChild(cats[m.cat]);
      }
      var opt = document.createElement("option");
      opt.value = m.id;
      opt.textContent = m.name;
      cats[m.cat].appendChild(opt);
    });
    function onMethodChange() {
      var m = currentMethod();
      document.getElementById("methodHelp").textContent = m.help;
      buildParams(m);
      document.getElementById("resultBlock").hidden = true;
      showError("");
    }
    sel.addEventListener("change", onMethodChange);
    onMethodChange();

    document.getElementById("runBtn").addEventListener("click", run);
    document.getElementById("loadSelectionBtn").addEventListener("click", loadSelection);
    document.getElementById("writeBackBtn").addEventListener("click", writeBack);
    document.getElementById("copyBtn").addEventListener("click", function () {
      var grid = resultToGrid();
      var text = grid.map(function (r) { return r.join("\t"); }).join("\n");
      if (navigator.clipboard) navigator.clipboard.writeText(text);
    });
    document.getElementById("sampleBtn").addEventListener("click", function () {
      var m = currentMethod();
      document.getElementById("dataInput").value = m.sample || SAMPLES[FORMAT_SAMPLE[m.format]] || "";
      currentGrid = null;
      document.getElementById("dataInfo").textContent = "";
    });
    document.getElementById("dataInput").addEventListener("input", function () {
      currentGrid = null;
    });

    var modeLabel = document.getElementById("modeLabel");
    function setDemo() {
      excelMode = false;
      modeLabel.textContent = "デモモード（ブラウザ単体動作）";
      document.getElementById("excelBlock").hidden = true;
      document.getElementById("writeBackBtn").textContent = "結果をCSVでダウンロード";
    }
    if (window.__FORCE_DEMO__) { setDemo(); return; }
    var officeReady = false;
    if (typeof Office !== "undefined" && Office.onReady) {
      Office.onReady(function (info) {
        officeReady = true;
        if (info && info.host === Office.HostType.Excel) {
          excelMode = true;
          modeLabel.textContent = "Excel 連携モード";
          document.getElementById("pasteBlock").querySelector("label").textContent =
            "データ（読み込んだ内容が表示されます。直接貼り付けも可）";
        } else {
          setDemo();
        }
      });
      setTimeout(function () { if (!officeReady) setDemo(); }, 3000);
    } else {
      setDemo();
    }
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", init);
  } else {
    init();
  }
})();
