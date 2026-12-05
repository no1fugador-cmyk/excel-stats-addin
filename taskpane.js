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
      run: function (d) { return S.xbarR(d.matrix); } }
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
    matrix: "matrix", gof: "gof", regression: "regression", cellsDB: "cellsDB"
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
