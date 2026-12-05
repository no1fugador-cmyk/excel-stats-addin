/* stats.js — Excel統計アドイン用 統計計算ライブラリ
 * 外部依存なしの純粋関数群。ブラウザ (window.StatsLib) と Node (module.exports) の両方で使える。
 * 実装はすべて自前（特殊関数・分布関数を含む）。
 */
(function (global) {
  "use strict";

  /* ================= 特殊関数 ================= */

  // log Gamma（Lanczos 近似）
  var LANCZOS = [
    0.99999999999980993, 676.5203681218851, -1259.1392167224028,
    771.32342877765313, -176.61502916214059, 12.507343278686905,
    -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7
  ];
  function gammaln(z) {
    if (z < 0.5) {
      return Math.log(Math.PI / Math.sin(Math.PI * z)) - gammaln(1 - z);
    }
    z -= 1;
    var x = LANCZOS[0], i, t;
    for (i = 1; i < 9; i++) x += LANCZOS[i] / (z + i);
    t = z + 7.5;
    return 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(t) - t + Math.log(x);
  }

  // 正則化下側不完全ガンマ関数 P(a, x)
  function gammaP(a, x) {
    if (x < 0 || a <= 0) return NaN;
    if (x === 0) return 0;
    if (x < a + 1) {
      // 級数展開
      var ap = a, sum = 1 / a, del = sum, n;
      for (n = 1; n <= 500; n++) {
        ap += 1;
        del *= x / ap;
        sum += del;
        if (Math.abs(del) < Math.abs(sum) * 1e-15) break;
      }
      return sum * Math.exp(-x + a * Math.log(x) - gammaln(a));
    }
    return 1 - gammaQcf(a, x);
  }
  // 正則化上側不完全ガンマ関数 Q(a, x)（連分数）
  function gammaQcf(a, x) {
    var FPMIN = 1e-300, b = x + 1 - a, c = 1 / FPMIN, d = 1 / b, h = d, i, an, del;
    for (i = 1; i <= 500; i++) {
      an = -i * (i - a);
      b += 2;
      d = an * d + b;
      if (Math.abs(d) < FPMIN) d = FPMIN;
      c = b + an / c;
      if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d;
      del = d * c;
      h *= del;
      if (Math.abs(del - 1) < 1e-15) break;
    }
    return Math.exp(-x + a * Math.log(x) - gammaln(a)) * h;
  }
  function gammaQ(a, x) {
    if (x < 0 || a <= 0) return NaN;
    if (x === 0) return 1;
    if (x < a + 1) return 1 - gammaP(a, x);
    return gammaQcf(a, x);
  }

  // 正則化不完全ベータ関数 I_x(a, b)（連分数）
  function betacf(a, b, x) {
    var MAXIT = 500, EPS = 3e-15, FPMIN = 1e-300;
    var qab = a + b, qap = a + 1, qam = a - 1;
    var c = 1, d = 1 - qab * x / qap, h, m, m2, aa, del;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    d = 1 / d; h = d;
    for (m = 1; m <= MAXIT; m++) {
      m2 = 2 * m;
      aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d; del = d * c; h *= del;
      if (Math.abs(del - 1) < EPS) break;
    }
    return h;
  }
  function betainc(x, a, b) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    var bt = Math.exp(gammaln(a + b) - gammaln(a) - gammaln(b) +
      a * Math.log(x) + b * Math.log(1 - x));
    if (x < (a + 1) / (a + b + 2)) return bt * betacf(a, b, x) / a;
    return 1 - bt * betacf(b, a, 1 - x) / b;
  }

  /* ================= 確率分布 ================= */

  function normPdf(x) { return Math.exp(-0.5 * x * x) / Math.sqrt(2 * Math.PI); }
  // 標準正規分布 CDF（不完全ガンマ関数経由で裾の精度を確保）
  function normCdf(x) {
    var q = gammaQ(0.5, 0.5 * x * x);
    return x >= 0 ? 1 - 0.5 * q : 0.5 * q;
  }
  // 標準正規分布の逆CDF（Acklam 近似 + Newton 補正）
  function normPpf(p) {
    if (p <= 0) return -Infinity;
    if (p >= 1) return Infinity;
    var a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285984469534e+02,
             1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00];
    var b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
             6.680131188771972e+01, -1.328068155288572e+01];
    var c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
             -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00];
    var d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
             3.754408661907416e+00];
    var plow = 0.02425, phigh = 1 - plow, q, r, x, i;
    if (p < plow) {
      q = Math.sqrt(-2 * Math.log(p));
      x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
          ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
    } else if (p <= phigh) {
      q = p - 0.5; r = q * q;
      x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
          (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
    } else {
      q = Math.sqrt(-2 * Math.log(1 - p));
      x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
           ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
    }
    for (i = 0; i < 2; i++) {
      var e = normCdf(x) - p, u = e * Math.sqrt(2 * Math.PI) * Math.exp(0.5 * x * x);
      x = x - u / (1 + 0.5 * x * u);
    }
    return x;
  }

  // t 分布 CDF
  function tCdf(t, df) {
    var x = df / (df + t * t);
    var ib = betainc(x, df / 2, 0.5);
    return t >= 0 ? 1 - 0.5 * ib : 0.5 * ib;
  }
  function tPdf(t, df) {
    return Math.exp(gammaln((df + 1) / 2) - gammaln(df / 2)) /
      Math.sqrt(df * Math.PI) * Math.pow(1 + t * t / df, -(df + 1) / 2);
  }
  // 逆CDF（二分法 + Newton）
  function invertCdf(cdf, p, lo, hi) {
    var i, mid;
    for (i = 0; i < 200; i++) {
      mid = 0.5 * (lo + hi);
      if (cdf(mid) < p) lo = mid; else hi = mid;
      if (hi - lo < 1e-12 * (1 + Math.abs(mid))) break;
    }
    return 0.5 * (lo + hi);
  }
  function tPpf(p, df) {
    if (p <= 0) return -Infinity;
    if (p >= 1) return Infinity;
    if (p === 0.5) return 0;
    var lo = -1, hi = 1;
    while (tCdf(lo, df) > p) lo *= 2;
    while (tCdf(hi, df) < p) hi *= 2;
    return invertCdf(function (t) { return tCdf(t, df); }, p, lo, hi);
  }

  // カイ二乗分布 CDF / 逆CDF
  function chi2Cdf(x, df) {
    if (x <= 0) return 0;
    return gammaP(df / 2, x / 2);
  }
  function chi2Ppf(p, df) {
    if (p <= 0) return 0;
    if (p >= 1) return Infinity;
    var lo = 0, hi = Math.max(1, df);
    while (chi2Cdf(hi, df) < p) hi *= 2;
    return invertCdf(function (x) { return chi2Cdf(x, df); }, p, lo, hi);
  }

  // F 分布 CDF / 逆CDF
  function fCdf(x, d1, d2) {
    if (x <= 0) return 0;
    return betainc((d1 * x) / (d1 * x + d2), d1 / 2, d2 / 2);
  }
  function fPpf(p, d1, d2) {
    if (p <= 0) return 0;
    if (p >= 1) return Infinity;
    var lo = 0, hi = 1;
    while (fCdf(hi, d1, d2) < p) hi *= 2;
    return invertCdf(function (x) { return fCdf(x, d1, d2); }, p, lo, hi);
  }

  // 二項分布の確率質量（対数経由で安定計算）
  function binomPmf(k, n, p) {
    if (k < 0 || k > n) return 0;
    return Math.exp(gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1) +
      k * Math.log(p) + (n - k) * Math.log(1 - p));
  }

  /* ---- スチューデント化範囲分布（Tukey HSD 用、数値積分） ---- */
  // Gauss-Legendre 求積点（n 点、区間 [a,b]）
  function gaussLegendre(n, a, b) {
    var xs = new Array(n), ws = new Array(n), i, j, z, z1, pp, p1, p2, p3;
    for (i = 0; i < Math.floor((n + 1) / 2); i++) {
      z = Math.cos(Math.PI * (i + 0.75) / (n + 0.5));
      for (j = 0; j < 100; j++) {
        p1 = 1; p2 = 0;
        for (var m = 0; m < n; m++) {
          p3 = p2; p2 = p1;
          p1 = ((2 * m + 1) * z * p2 - m * p3) / (m + 1);
        }
        pp = n * (z * p1 - p2) / (z * z - 1);
        z1 = z; z = z1 - p1 / pp;
        if (Math.abs(z - z1) < 1e-15) break;
      }
      xs[i] = -z; xs[n - 1 - i] = z;
      ws[i] = 2 / ((1 - z * z) * pp * pp);
      ws[n - 1 - i] = ws[i];
    }
    var xm = 0.5 * (b + a), xl = 0.5 * (b - a), out = [];
    for (i = 0; i < n; i++) out.push([xm + xl * xs[i], xl * ws[i]]);
    return out;
  }
  function quadPanels(panels, n, f) {
    var total = 0, pi, pts, i;
    for (pi = 0; pi < panels.length; pi++) {
      pts = gaussLegendre(n, panels[pi][0], panels[pi][1]);
      for (i = 0; i < pts.length; i++) total += pts[i][1] * f(pts[i][0]);
    }
    return total;
  }
  // k 個の標準正規の範囲が w 以下である確率
  function rangeProb(w, k) {
    if (w <= 0) return 0;
    return quadPanels([[-8, -2.5], [-2.5, 2.5], [2.5, 8]], 24, function (z) {
      var d = normCdf(z) - normCdf(z - w);
      if (d <= 0) return 0;
      return k * normPdf(z) * Math.pow(d, k - 1);
    });
  }
  // スチューデント化範囲分布の CDF: P(Q <= q), Q = Range / sqrt(chi2_df/df)
  function studentizedRangeCdf(q, k, df) {
    if (q <= 0) return 0;
    var sHi = Math.sqrt(chi2Ppf(1 - 1e-10, df) / df);
    var panels = [], np = 6, i;
    for (i = 0; i < np; i++) panels.push([sHi * i / np, sHi * (i + 1) / np]);
    var logCoef = Math.log(2) + (df / 2) * Math.log(df / 2) - gammaln(df / 2);
    return quadPanels(panels, 20, function (s) {
      var dens = Math.exp(logCoef + (df - 1) * Math.log(s) - df * s * s / 2);
      return dens * rangeProb(q * s, k);
    });
  }
  function studentizedRangePpf(p, k, df) {
    var lo = 0, hi = 1;
    while (studentizedRangeCdf(hi, k, df) < p) { hi *= 2; if (hi > 1e4) break; }
    return invertCdf(function (q) { return studentizedRangeCdf(q, k, df); }, p, lo, hi);
  }

  /* ================= 基本統計ユーティリティ ================= */

  function cleanNums(arr) {
    var out = [];
    for (var i = 0; i < arr.length; i++) {
      var v = typeof arr[i] === "number" ? arr[i] : parseFloat(arr[i]);
      if (typeof v === "number" && isFinite(v)) out.push(v);
    }
    return out;
  }
  function sum(a) { var s = 0; for (var i = 0; i < a.length; i++) s += a[i]; return s; }
  function mean(a) { return sum(a) / a.length; }
  function moments(a) {
    // 中心モーメント m2, m3, m4（分母 n）
    var n = a.length, m = mean(a), s2 = 0, s3 = 0, s4 = 0, i, d;
    for (i = 0; i < n; i++) {
      d = a[i] - m;
      s2 += d * d; s3 += d * d * d; s4 += d * d * d * d;
    }
    return { n: n, mean: m, m2: s2 / n, m3: s3 / n, m4: s4 / n, ss: s2 };
  }
  function variance(a) { // 不偏分散（分母 n-1）
    var mo = moments(a);
    return mo.ss / (mo.n - 1);
  }
  function sd(a) { return Math.sqrt(variance(a)); }
  function sortedCopy(a) { return a.slice().sort(function (x, y) { return x - y; }); }
  // 分位数（線形補間、Excel PERCENTILE.INC / numpy 既定と同方式）
  function quantile(sorted, p) {
    var n = sorted.length;
    if (n === 0) return NaN;
    if (n === 1) return sorted[0];
    var h = (n - 1) * p, j = Math.floor(h), g = h - j;
    if (j + 1 >= n) return sorted[n - 1];
    return sorted[j] + g * (sorted[j + 1] - sorted[j]);
  }
  // 順位（タイは平均順位）
  function ranks(a) {
    var idx = a.map(function (v, i) { return [v, i]; })
      .sort(function (p, q) { return p[0] - q[0]; });
    var out = new Array(a.length), i = 0, j, avg;
    while (i < idx.length) {
      j = i;
      while (j + 1 < idx.length && idx[j + 1][0] === idx[i][0]) j++;
      avg = (i + j) / 2 + 1;
      for (var m = i; m <= j; m++) out[idx[m][1]] = avg;
      i = j + 1;
    }
    return out;
  }
  // タイの補正項 Σ(t^3 - t)
  function tieCorrection(a) {
    var s = sortedCopy(a), total = 0, i = 0, j, t;
    while (i < s.length) {
      j = i;
      while (j + 1 < s.length && s[j + 1] === s[i]) j++;
      t = j - i + 1;
      if (t > 1) total += t * t * t - t;
      i = j + 1;
    }
    return total;
  }
  // 行列の逆行列（Gauss-Jordan、部分ピボット）
  function matInverse(A) {
    var n = A.length, i, j, k, piv, f;
    var M = A.map(function (row, r) {
      var ext = row.slice();
      for (j = 0; j < n; j++) ext.push(r === j ? 1 : 0);
      return ext;
    });
    for (i = 0; i < n; i++) {
      piv = i;
      for (k = i + 1; k < n; k++) if (Math.abs(M[k][i]) > Math.abs(M[piv][i])) piv = k;
      if (Math.abs(M[piv][i]) < 1e-12) return null;
      if (piv !== i) { var tmp = M[i]; M[i] = M[piv]; M[piv] = tmp; }
      var d = M[i][i];
      for (j = 0; j < 2 * n; j++) M[i][j] /= d;
      for (k = 0; k < n; k++) {
        if (k === i) continue;
        f = M[k][i];
        if (f !== 0) for (j = 0; j < 2 * n; j++) M[k][j] -= f * M[i][j];
      }
    }
    return M.map(function (row) { return row.slice(n); });
  }
  function matMul(A, B) {
    var n = A.length, m = B[0].length, p = B.length, out = [], i, j, k, s;
    for (i = 0; i < n; i++) {
      out.push([]);
      for (j = 0; j < m; j++) {
        s = 0;
        for (k = 0; k < p; k++) s += A[i][k] * B[k][j];
        out[i].push(s);
      }
    }
    return out;
  }
  function transpose(A) {
    return A[0].map(function (_, j) { return A.map(function (row) { return row[j]; }); });
  }

  /* ================= 1. 記述統計量 ================= */
  function describe(data) {
    var a = cleanNums(data), n = a.length;
    if (n < 2) throw new Error("データが2件以上必要です");
    var mo = moments(a), srt = sortedCopy(a);
    var varU = mo.ss / (n - 1), sdU = Math.sqrt(varU);
    var skew = NaN, kurt = NaN;
    if (mo.m2 > 0) {
      if (n >= 3) skew = Math.sqrt(n * (n - 1)) / (n - 2) * (mo.m3 / Math.pow(mo.m2, 1.5));
      if (n >= 4) {
        var g2 = mo.m4 / (mo.m2 * mo.m2) - 3;
        kurt = (n - 1) / ((n - 2) * (n - 3)) * ((n + 1) * g2 + 6);
      }
    }
    var q1 = quantile(srt, 0.25), med = quantile(srt, 0.5), q3 = quantile(srt, 0.75);
    var st = {
      n: n, mean: mo.mean, variance: varU, sd: sdU, se: sdU / Math.sqrt(n),
      min: srt[0], q1: q1, median: med, q3: q3, max: srt[n - 1],
      range: srt[n - 1] - srt[0], iqr: q3 - q1, sum: sum(a),
      skewness: skew, kurtosis: kurt, cv: mo.mean !== 0 ? sdU / mo.mean : NaN
    };
    return {
      title: "記述統計量", stat: st,
      display: [{ caption: "基本統計量", headers: ["統計量", "値"], rows: [
        ["標本数 (n)", st.n], ["合計", st.sum], ["平均", st.mean],
        ["分散（不偏）", st.variance], ["標準偏差", st.sd], ["標準誤差", st.se],
        ["最小値", st.min], ["第1四分位数", st.q1], ["中央値", st.median],
        ["第3四分位数", st.q3], ["最大値", st.max], ["範囲", st.range],
        ["四分位範囲", st.iqr], ["歪度", st.skewness], ["尖度（超過）", st.kurtosis],
        ["変動係数", st.cv]
      ] }]
    };
  }

  /* ================= 2. 度数分布 ================= */
  function frequency(data, opts) {
    opts = opts || {};
    var a = cleanNums(data), n = a.length;
    if (n < 2) throw new Error("データが2件以上必要です");
    var srt = sortedCopy(a), min = srt[0], max = srt[n - 1];
    var k = opts.classCount || Math.ceil(Math.log2(n)) + 1; // Sturges の公式
    var rawWidth = (max - min) / k;
    var width = opts.classWidth;
    if (!width) {
      if (rawWidth === 0) { width = 1; }
      else {
        var mag = Math.pow(10, Math.floor(Math.log10(rawWidth)));
        var norm = rawWidth / mag;
        var nice = norm <= 1 ? 1 : norm <= 2 ? 2 : norm <= 2.5 ? 2.5 : norm <= 5 ? 5 : 10;
        width = nice * mag;
      }
    }
    var start = Math.floor(min / width) * width;
    var classes = [], lo = start, counts;
    while (lo <= max) {
      classes.push(lo);
      lo += width;
      if (classes.length > 1000) break;
    }
    counts = classes.map(function () { return 0; });
    a.forEach(function (v) {
      var idx = Math.floor((v - start) / width);
      if (idx >= counts.length) idx = counts.length - 1;
      if (idx < 0) idx = 0;
      counts[idx]++;
    });
    var rows = [], cum = 0;
    classes.forEach(function (cLo, i) {
      cum += counts[i];
      rows.push([
        cLo.toPrecision(6).replace(/\.?0+$/, "") + " 以上 " +
          (cLo + width).toPrecision(6).replace(/\.?0+$/, "") + " 未満",
        counts[i], counts[i] / n, cum, cum / n
      ]);
    });
    return {
      title: "度数分布", stat: { classWidth: width, classCount: classes.length, counts: counts },
      chart: { type: "histogram", counts: counts, start: start, width: width, label: "度数分布" },
      display: [{ caption: "度数分布表（階級数 " + classes.length + "、階級幅 " + width + "）",
        headers: ["階級", "度数", "相対度数", "累積度数", "累積相対度数"], rows: rows }]
    };
  }

  /* ================= 3. 外れ値検定（Grubbs、両側） ================= */
  function grubbs(data, alpha) {
    alpha = alpha || 0.05;
    var a = cleanNums(data), n = a.length;
    if (n < 3) throw new Error("Grubbs検定には3件以上のデータが必要です");
    var m = mean(a), s = sd(a);
    var maxDev = -1, idx = -1, i;
    for (i = 0; i < n; i++) {
      var d = Math.abs(a[i] - m);
      if (d > maxDev) { maxDev = d; idx = i; }
    }
    var G = maxDev / s;
    // G から等価な t 統計量へ変換し、Bonferroni 型の p 値を出す
    var denom = (n - 1) * (n - 1) / n - G * G;
    var t = denom > 0 ? Math.sqrt(G * G * (n - 2) / denom) : Infinity;
    var p = Math.min(1, 2 * n * (1 - tCdf(t, n - 2)));
    function crit(al) {
      var tc = tPpf(1 - al / (2 * n), n - 2);
      return (n - 1) / Math.sqrt(n) * Math.sqrt(tc * tc / (n - 2 + tc * tc));
    }
    var st = { n: n, value: a[idx], index: idx, G: G, p: p,
      crit05: crit(0.05), crit01: crit(0.01) };
    return {
      title: "外れ値検定（Grubbs）", stat: st,
      display: [{ caption: "検定結果", headers: ["項目", "値"], rows: [
        ["最も外れた値", st.value], ["平均からの偏差", maxDev],
        ["検定統計量 G", G], ["p値（近似）", p],
        ["臨界値（α=0.05）", st.crit05], ["臨界値（α=0.01）", st.crit01],
        ["判定（α=0.05）", G > st.crit05 ? "外れ値と判定" : "外れ値とは言えない"]
      ] }],
      notes: ["両側検定。最も平均から離れた1点のみを対象とします。"]
    };
  }

  /* ================= 4. 正規性の検定（Jarque-Bera） ================= */
  function jarqueBera(data) {
    var a = cleanNums(data), n = a.length;
    if (n < 3) throw new Error("データが3件以上必要です");
    var mo = moments(a);
    var S = mo.m3 / Math.pow(mo.m2, 1.5);        // 歪度（モーメント比）
    var K = mo.m4 / (mo.m2 * mo.m2);              // 尖度（モーメント比）
    var JB = n / 6 * (S * S + Math.pow(K - 3, 2) / 4);
    var p = 1 - chi2Cdf(JB, 2);
    var st = { n: n, JB: JB, p: p, skewness: S, kurtosis: K };
    return {
      title: "正規性の検定（Jarque-Bera）", stat: st,
      display: [{ caption: "検定結果", headers: ["項目", "値"], rows: [
        ["標本数 (n)", n], ["歪度", S], ["尖度", K],
        ["検定統計量 JB", JB], ["自由度", 2], ["p値", p],
        ["判定（α=0.05）", p < 0.05 ? "正規分布に従うとは言えない" : "正規分布と矛盾しない"]
      ] }]
    };
  }

  /* ================= 5. 相関行列・偏相関行列・順位相関 ================= */
  function pearsonPair(x, y) {
    var n = x.length, mx = mean(x), my = mean(y), sxy = 0, sxx = 0, syy = 0, i;
    for (i = 0; i < n; i++) {
      sxy += (x[i] - mx) * (y[i] - my);
      sxx += (x[i] - mx) * (x[i] - mx);
      syy += (y[i] - my) * (y[i] - my);
    }
    var r = sxy / Math.sqrt(sxx * syy);
    var t = r * Math.sqrt((n - 2) / (1 - r * r));
    var p = 2 * (1 - tCdf(Math.abs(t), n - 2));
    return { r: r, t: t, p: p, n: n };
  }
  function pairedCols(cols) {
    // 列ごとに欠損を落とし、行単位でそろえる
    var n = cols[0].length, xs = [], i, j, ok, row;
    var out = cols.map(function () { return []; });
    for (i = 0; i < n; i++) {
      ok = true; row = [];
      for (j = 0; j < cols.length; j++) {
        var v = typeof cols[j][i] === "number" ? cols[j][i] : parseFloat(cols[j][i]);
        if (!isFinite(v)) { ok = false; break; }
        row.push(v);
      }
      if (ok) for (j = 0; j < cols.length; j++) out[j].push(row[j]);
    }
    return out;
  }
  function correlationMatrix(cols, labels) {
    var cs = pairedCols(cols), k = cs.length;
    if (k < 2) throw new Error("2列以上のデータが必要です");
    if (cs[0].length < 3) throw new Error("データが3行以上必要です");
    labels = labels || cs.map(function (_, i) { return "変数" + (i + 1); });
    var R = [], P = [], i, j, pr;
    for (i = 0; i < k; i++) {
      R.push([]); P.push([]);
      for (j = 0; j < k; j++) {
        if (i === j) { R[i].push(1); P[i].push(NaN); }
        else { pr = pearsonPair(cs[i], cs[j]); R[i].push(pr.r); P[i].push(pr.p); }
      }
    }
    function toRows(M) {
      return M.map(function (row, r) {
        return [labels[r]].concat(row.map(function (v) { return v; }));
      });
    }
    return {
      title: "相関行列", stat: { r: R, p: P, n: cs[0].length },
      display: [
        { caption: "ピアソンの相関係数行列（n=" + cs[0].length + "）",
          headers: [""].concat(labels), rows: toRows(R) },
        { caption: "無相関検定の p値", headers: [""].concat(labels), rows: toRows(P) }
      ]
    };
  }
  function partialCorrelationMatrix(cols, labels) {
    var base = correlationMatrix(cols, labels);
    var R = base.stat.r, k = R.length;
    var inv = matInverse(R);
    if (!inv) throw new Error("相関行列が特異なため偏相関を計算できません");
    labels = labels || R.map(function (_, i) { return "変数" + (i + 1); });
    var n = base.stat.n, df = n - k; // 偏相関の検定自由度 = n - (k-2) - 2
    var PC = [], PP = [], i, j;
    for (i = 0; i < k; i++) {
      PC.push([]); PP.push([]);
      for (j = 0; j < k; j++) {
        if (i === j) { PC[i].push(1); PP[i].push(NaN); }
        else {
          var pc = -inv[i][j] / Math.sqrt(inv[i][i] * inv[j][j]);
          PC[i].push(pc);
          var t = pc * Math.sqrt(df / (1 - pc * pc));
          PP[i].push(2 * (1 - tCdf(Math.abs(t), df)));
        }
      }
    }
    function toRows(M) {
      return M.map(function (row, r) { return [labels[r]].concat(row); });
    }
    return {
      title: "偏相関行列", stat: { r: PC, p: PP, n: n },
      display: [
        { caption: "偏相関係数行列（他の全変数の影響を除去）",
          headers: [""].concat(labels), rows: toRows(PC) },
        { caption: "p値", headers: [""].concat(labels), rows: toRows(PP) }
      ]
    };
  }
  function spearmanMatrix(cols, labels) {
    var cs = pairedCols(cols), k = cs.length;
    if (k < 2) throw new Error("2列以上のデータが必要です");
    labels = labels || cs.map(function (_, i) { return "変数" + (i + 1); });
    var rk = cs.map(ranks), R = [], P = [], i, j, pr;
    for (i = 0; i < k; i++) {
      R.push([]); P.push([]);
      for (j = 0; j < k; j++) {
        if (i === j) { R[i].push(1); P[i].push(NaN); }
        else { pr = pearsonPair(rk[i], rk[j]); R[i].push(pr.r); P[i].push(pr.p); }
      }
    }
    function toRows(M) {
      return M.map(function (row, r) { return [labels[r]].concat(row); });
    }
    return {
      title: "スピアマンの順位相関行列", stat: { r: R, p: P, n: cs[0].length },
      display: [
        { caption: "スピアマンの順位相関係数行列（n=" + cs[0].length + "）",
          headers: [""].concat(labels), rows: toRows(R) },
        { caption: "p値（t近似）", headers: [""].concat(labels), rows: toRows(P) }
      ]
    };
  }

  /* ================= 6. 母平均の推定 / 7-9. t検定 ================= */
  function tailP(t, df, alternative) {
    if (alternative === "less") return tCdf(t, df);
    if (alternative === "greater") return 1 - tCdf(t, df);
    return 2 * (1 - tCdf(Math.abs(t), df));
  }
  function meanCI(data, conf) {
    conf = conf || 0.95;
    var a = cleanNums(data), n = a.length;
    if (n < 2) throw new Error("データが2件以上必要です");
    var m = mean(a), s = sd(a), se = s / Math.sqrt(n);
    var tc = tPpf((1 + conf) / 2, n - 1);
    var half = tc * se;
    var st = { n: n, mean: m, sd: s, se: se, conf: conf, lower: m - half, upper: m + half, tCrit: tc };
    return {
      title: "母平均の推定", stat: st,
      display: [{ caption: "母平均の " + Math.round(conf * 100) + "% 信頼区間", headers: ["項目", "値"], rows: [
        ["標本数 (n)", n], ["標本平均", m], ["標準偏差", s], ["標準誤差", se],
        ["信頼区間の下限", st.lower], ["信頼区間の上限", st.upper]
      ] }]
    };
  }
  function tTestOneSample(data, mu0, alternative) {
    mu0 = mu0 || 0; alternative = alternative || "two-sided";
    var a = cleanNums(data), n = a.length;
    if (n < 2) throw new Error("データが2件以上必要です");
    var m = mean(a), s = sd(a), se = s / Math.sqrt(n);
    var t = (m - mu0) / se, df = n - 1, p = tailP(t, df, alternative);
    var st = { n: n, mean: m, sd: s, t: t, df: df, p: p, mu0: mu0 };
    return {
      title: "1標本t検定", stat: st,
      display: [{ caption: "検定結果（帰無仮説：母平均 = " + mu0 + "）", headers: ["項目", "値"], rows: [
        ["標本数 (n)", n], ["標本平均", m], ["標準偏差", s],
        ["t値", t], ["自由度", df], ["p値", p]
      ] }]
    };
  }
  function tTestTwoSample(x, y, opts) {
    opts = opts || {};
    var alternative = opts.alternative || "two-sided";
    var a = cleanNums(x), b = cleanNums(y), n1 = a.length, n2 = b.length;
    if (n1 < 2 || n2 < 2) throw new Error("各群2件以上のデータが必要です");
    var m1 = mean(a), m2 = mean(b), v1 = variance(a), v2 = variance(b), t, df, se, method;
    if (opts.equalVar) {
      var sp2 = ((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2);
      se = Math.sqrt(sp2 * (1 / n1 + 1 / n2));
      t = (m1 - m2) / se; df = n1 + n2 - 2; method = "等分散を仮定（Student）";
    } else {
      se = Math.sqrt(v1 / n1 + v2 / n2);
      t = (m1 - m2) / se;
      df = Math.pow(v1 / n1 + v2 / n2, 2) /
        (Math.pow(v1 / n1, 2) / (n1 - 1) + Math.pow(v2 / n2, 2) / (n2 - 1));
      method = "等分散を仮定しない（Welch）";
    }
    var p = tailP(t, df, alternative);
    var st = { n1: n1, n2: n2, mean1: m1, mean2: m2, sd1: Math.sqrt(v1), sd2: Math.sqrt(v2),
      t: t, df: df, p: p, method: method };
    return {
      title: "2標本t検定", stat: st,
      display: [{ caption: "検定結果（" + method + "）", headers: ["項目", "値"], rows: [
        ["第1群：標本数 / 平均 / 標準偏差", n1 + " / " + m1 + " / " + Math.sqrt(v1)],
        ["第2群：標本数 / 平均 / 標準偏差", n2 + " / " + m2 + " / " + Math.sqrt(v2)],
        ["t値", t], ["自由度", df], ["p値", p]
      ] }]
    };
  }
  function tTestPaired(x, y, alternative) {
    alternative = alternative || "two-sided";
    var a = cleanNums(x), b = cleanNums(y);
    if (a.length !== b.length) throw new Error("対応のある2群は同じ件数にしてください");
    var d = a.map(function (v, i) { return v - b[i]; });
    var res = tTestOneSample(d, 0, alternative);
    res.title = "対応のあるt検定";
    res.stat.diffs = d;
    res.display[0].caption = "差（第1群 − 第2群）に対する検定結果";
    return res;
  }

  /* ================= 10. 等分散性の検定（F検定） ================= */
  function fTestVariances(x, y) {
    var a = cleanNums(x), b = cleanNums(y), n1 = a.length, n2 = b.length;
    if (n1 < 2 || n2 < 2) throw new Error("各群2件以上のデータが必要です");
    var v1 = variance(a), v2 = variance(b);
    var F = v1 / v2, df1 = n1 - 1, df2 = n2 - 1;
    var cdf = fCdf(F, df1, df2);
    var p = 2 * Math.min(cdf, 1 - cdf);
    var st = { n1: n1, n2: n2, var1: v1, var2: v2, F: F, df1: df1, df2: df2, p: p };
    return {
      title: "等分散性の検定（F検定）", stat: st,
      display: [{ caption: "検定結果", headers: ["項目", "値"], rows: [
        ["第1群の分散", v1], ["第2群の分散", v2],
        ["F値", F], ["自由度", df1 + ", " + df2], ["p値（両側）", p]
      ] }]
    };
  }

  /* ================= 11. マン=ホイットニーのU検定 ================= */
  function mannWhitney(x, y, alternative) {
    alternative = alternative || "two-sided";
    var a = cleanNums(x), b = cleanNums(y), n1 = a.length, n2 = b.length;
    if (n1 < 1 || n2 < 1) throw new Error("データが不足しています");
    var all = a.concat(b), rk = ranks(all);
    var R1 = sum(rk.slice(0, n1));
    var U1 = R1 - n1 * (n1 + 1) / 2, U2 = n1 * n2 - U1;
    var N = n1 + n2, mu = n1 * n2 / 2;
    var tie = tieCorrection(all);
    var varU = n1 * n2 / 12 * ((N + 1) - tie / (N * (N - 1)));
    var sdU = Math.sqrt(varU);
    var diff = U1 - mu;
    var dc = diff > 0 ? diff - 0.5 : diff < 0 ? diff + 0.5 : 0; // 連続性補正
    var z = dc / sdU, p;
    if (alternative === "less") p = normCdf(z);
    else if (alternative === "greater") p = 1 - normCdf(z);
    else p = 2 * (1 - normCdf(Math.abs(z)));
    var st = { n1: n1, n2: n2, U: U1, U2: U2, R1: R1, z: z, p: p };
    return {
      title: "マン=ホイットニーのU検定", stat: st,
      display: [{ caption: "検定結果（正規近似、連続性補正あり）", headers: ["項目", "値"], rows: [
        ["第1群の順位和", R1], ["U値（第1群）", U1], ["U値（第2群）", U2],
        ["z値", z], ["p値", p]
      ] }]
    };
  }

  /* ================= 12. ウィルコクソンの符号付き順位検定 ================= */
  function wilcoxonSignedRank(x, y, alternative) {
    alternative = alternative || "two-sided";
    var a = cleanNums(x), b = cleanNums(y);
    if (a.length !== b.length) throw new Error("対応のある2群は同じ件数にしてください");
    var diffs = [], i;
    for (i = 0; i < a.length; i++) if (a[i] - b[i] !== 0) diffs.push(a[i] - b[i]);
    var n = diffs.length;
    if (n === 0) throw new Error("差がすべて0のため検定できません");
    var abs = diffs.map(Math.abs), rk = ranks(abs);
    var Wp = 0, Wm = 0;
    for (i = 0; i < n; i++) { if (diffs[i] > 0) Wp += rk[i]; else Wm += rk[i]; }
    var mu = n * (n + 1) / 4;
    var varW = n * (n + 1) * (2 * n + 1) / 24 - tieCorrection(abs) / 48;
    var sdW = Math.sqrt(varW);
    var diff = Wp - mu;
    var dc = diff > 0 ? diff - 0.5 : diff < 0 ? diff + 0.5 : 0;
    var z = dc / sdW, p;
    if (alternative === "less") p = normCdf(z);
    else if (alternative === "greater") p = 1 - normCdf(z);
    else p = 2 * (1 - normCdf(Math.abs(z)));
    var st = { n: n, Wplus: Wp, Wminus: Wm, z: z, p: p };
    return {
      title: "ウィルコクソンの符号付き順位検定", stat: st,
      display: [{ caption: "検定結果（正規近似、連続性補正あり、差=0は除外）", headers: ["項目", "値"], rows: [
        ["有効ペア数", n], ["正の順位和 W+", Wp], ["負の順位和 W−", Wm],
        ["z値", z], ["p値", p]
      ] }]
    };
  }

  /* ================= 13. 符号検定 ================= */
  function signTest(x, y) {
    var a = cleanNums(x), b = cleanNums(y);
    if (a.length !== b.length) throw new Error("対応のある2群は同じ件数にしてください");
    var nplus = 0, nminus = 0, i;
    for (i = 0; i < a.length; i++) {
      if (a[i] > b[i]) nplus++;
      else if (a[i] < b[i]) nminus++;
    }
    var n = nplus + nminus;
    if (n === 0) throw new Error("符号の付くペアがありません");
    var pObs = binomPmf(nplus, n, 0.5), psum = 0;
    for (i = 0; i <= n; i++) {
      var pi = binomPmf(i, n, 0.5);
      if (pi <= pObs * (1 + 1e-9)) psum += pi;
    }
    var st = { n: n, nPlus: nplus, nMinus: nminus, p: Math.min(1, psum) };
    return {
      title: "符号検定", stat: st,
      display: [{ caption: "検定結果（二項分布、両側）", headers: ["項目", "値"], rows: [
        ["有効ペア数", n], ["正の符号", nplus], ["負の符号", nminus], ["p値", st.p]
      ] }]
    };
  }

  /* ================= 14. 適合度のカイ二乗検定 ================= */
  function chiSquareGOF(observed, probs) {
    var obs = cleanNums(observed), k = obs.length, N = sum(obs), i;
    if (k < 2) throw new Error("カテゴリが2つ以上必要です");
    var exp;
    if (probs && probs.length === k) {
      var ps = sum(probs);
      exp = probs.map(function (p) { return N * p / ps; });
    } else {
      exp = obs.map(function () { return N / k; });
    }
    var stat = 0;
    for (i = 0; i < k; i++) stat += Math.pow(obs[i] - exp[i], 2) / exp[i];
    var df = k - 1, p = 1 - chi2Cdf(stat, df);
    var st = { chi2: stat, df: df, p: p, expected: exp };
    return {
      title: "適合度のカイ二乗検定", stat: st,
      display: [
        { caption: "観測度数と期待度数", headers: ["カテゴリ", "観測度数", "期待度数"],
          rows: obs.map(function (o, j) { return ["カテゴリ" + (j + 1), o, exp[j]]; }) },
        { caption: "検定結果", headers: ["項目", "値"], rows: [
          ["カイ二乗値", stat], ["自由度", df], ["p値", p]
        ] }
      ]
    };
  }

  /* ================= 15. 独立性のカイ二乗検定 ================= */
  function chiSquareIndependence(table) {
    var rows = table.length, cols = table[0].length, i, j;
    var rowSum = table.map(sum), colSum = [], N = sum(rowSum);
    for (j = 0; j < cols; j++) {
      var s = 0;
      for (i = 0; i < rows; i++) s += table[i][j];
      colSum.push(s);
    }
    var stat = 0, expRows = [];
    for (i = 0; i < rows; i++) {
      expRows.push([]);
      for (j = 0; j < cols; j++) {
        var e = rowSum[i] * colSum[j] / N;
        expRows[i].push(e);
        stat += Math.pow(table[i][j] - e, 2) / e;
      }
    }
    var df = (rows - 1) * (cols - 1), p = 1 - chi2Cdf(stat, df);
    var st = { chi2: stat, df: df, p: p, expected: expRows };
    return {
      title: "独立性のカイ二乗検定", stat: st,
      display: [
        { caption: "期待度数", headers: ["行＼列"].concat(expRows[0].map(function (_, j2) { return "列" + (j2 + 1); })),
          rows: expRows.map(function (r, i2) { return ["行" + (i2 + 1)].concat(r); }) },
        { caption: "検定結果", headers: ["項目", "値"], rows: [
          ["カイ二乗値", stat], ["自由度", df], ["p値", p]
        ] }
      ],
      notes: ["Yates の連続性補正は行っていません。"]
    };
  }

  /* ================= 16. フィッシャーの正確確率検定（2×2） ================= */
  function fisherExact(t2x2, alternative) {
    alternative = alternative || "two-sided";
    var a = t2x2[0][0], b = t2x2[0][1], c = t2x2[1][0], d = t2x2[1][1];
    var r1 = a + b, c1 = a + c, N = a + b + c + d;
    function logC(nn, kk) {
      if (kk < 0 || kk > nn) return -Infinity;
      return gammaln(nn + 1) - gammaln(kk + 1) - gammaln(nn - kk + 1);
    }
    function prob(x) { return Math.exp(logC(r1, x) + logC(N - r1, c1 - x) - logC(N, c1)); }
    var pObs = prob(a), lo = Math.max(0, c1 - (N - r1)), hi = Math.min(r1, c1), p, x;
    if (alternative === "greater") {
      p = 0; for (x = a; x <= hi; x++) p += prob(x);
    } else if (alternative === "less") {
      p = 0; for (x = lo; x <= a; x++) p += prob(x);
    } else {
      p = 0;
      for (x = lo; x <= hi; x++) {
        var px = prob(x);
        if (px <= pObs * (1 + 1e-9)) p += px;
      }
    }
    var odds = (a * d) / (b * c);
    var st = { oddsRatio: odds, p: Math.min(1, p) };
    return {
      title: "フィッシャーの正確確率検定", stat: st,
      display: [{ caption: "検定結果（2×2表）", headers: ["項目", "値"], rows: [
        ["オッズ比", odds], ["p値", st.p]
      ] }]
    };
  }

  /* ================= 17. 一元配置分散分析 ================= */
  function anovaOneWay(groups, labels) {
    var gs = groups.map(cleanNums), k = gs.length;
    if (k < 2) throw new Error("2群以上のデータが必要です");
    labels = labels || gs.map(function (_, i) { return "群" + (i + 1); });
    var ns = gs.map(function (g) { return g.length; });
    var N = sum(ns);
    if (ns.some(function (n) { return n < 1; })) throw new Error("空の群があります");
    var means = gs.map(mean);
    var grand = sum(gs.map(function (g, i) { return sum(g); })) / N;
    var ssb = 0, ssw = 0, i, j;
    for (i = 0; i < k; i++) {
      ssb += ns[i] * Math.pow(means[i] - grand, 2);
      for (j = 0; j < ns[i]; j++) ssw += Math.pow(gs[i][j] - means[i], 2);
    }
    var dfB = k - 1, dfW = N - k;
    var msb = ssb / dfB, msw = ssw / dfW;
    var F = msb / msw, p = 1 - fCdf(F, dfB, dfW);
    var st = { ssBetween: ssb, ssWithin: ssw, ssTotal: ssb + ssw, dfBetween: dfB,
      dfWithin: dfW, msBetween: msb, msWithin: msw, F: F, p: p,
      means: means, ns: ns, grandMean: grand, groups: gs, labels: labels };
    return {
      title: "一元配置分散分析", stat: st,
      display: [
        { caption: "各群の要約", headers: ["群", "n", "平均", "標準偏差"],
          rows: gs.map(function (g, i2) { return [labels[i2], ns[i2], means[i2], g.length > 1 ? sd(g) : NaN]; }) },
        { caption: "分散分析表", headers: ["変動要因", "平方和", "自由度", "平均平方", "F値", "p値"], rows: [
          ["群間", ssb, dfB, msb, F, p],
          ["群内", ssw, dfW, msw, "", ""],
          ["全体", ssb + ssw, N - 1, "", "", ""]
        ] }
      ]
    };
  }

  /* ================= 19. Tukey HSD 多重比較 ================= */
  function tukeyHSD(groups, labels, conf) {
    conf = conf || 0.95;
    var an = anovaOneWay(groups, labels);
    var st0 = an.stat, k = st0.means.length, mse = st0.msWithin, dfE = st0.dfWithin;
    var qCrit = studentizedRangePpf(conf, k, dfE);
    var rows = [], pairs = [], i, j;
    for (i = 0; i < k; i++) {
      for (j = i + 1; j < k; j++) {
        var diff = st0.means[i] - st0.means[j];
        var se = Math.sqrt(mse / 2 * (1 / st0.ns[i] + 1 / st0.ns[j]));
        var q = Math.abs(diff) / se;
        var p = 1 - studentizedRangeCdf(q, k, dfE);
        var half = qCrit * se;
        pairs.push({ i: i, j: j, diff: diff, q: q, p: p, lower: diff - half, upper: diff + half });
        rows.push([st0.labels[i] + " − " + st0.labels[j], diff, diff - half, diff + half, q, p,
          p < 1 - conf ? "有意差あり" : ""]);
      }
    }
    return {
      title: "Tukey HSD 多重比較", stat: { pairs: pairs, qCrit: qCrit, mse: mse, dfError: dfE },
      display: [{ caption: "すべての群ペアの比較（信頼水準 " + Math.round(conf * 100) + "%）",
        headers: ["ペア", "平均の差", "信頼区間 下限", "信頼区間 上限", "q値", "p値", "判定"],
        rows: rows }]
    };
  }

  /* ================= 18a. 二元配置分散分析（繰り返しなし） ================= */
  function anovaTwoWayNoRep(matrix) {
    var a = matrix.length, b = matrix[0].length, i, j;
    if (a < 2 || b < 2) throw new Error("行・列とも2水準以上必要です");
    var N = a * b, grand = 0;
    for (i = 0; i < a; i++) for (j = 0; j < b; j++) grand += matrix[i][j];
    grand /= N;
    var rowMean = matrix.map(mean);
    var colMean = [];
    for (j = 0; j < b; j++) {
      var s = 0;
      for (i = 0; i < a; i++) s += matrix[i][j];
      colMean.push(s / a);
    }
    var ssA = 0, ssB = 0, ssE = 0, ssT = 0;
    for (i = 0; i < a; i++) ssA += b * Math.pow(rowMean[i] - grand, 2);
    for (j = 0; j < b; j++) ssB += a * Math.pow(colMean[j] - grand, 2);
    for (i = 0; i < a; i++) for (j = 0; j < b; j++) {
      ssE += Math.pow(matrix[i][j] - rowMean[i] - colMean[j] + grand, 2);
      ssT += Math.pow(matrix[i][j] - grand, 2);
    }
    var dfA = a - 1, dfB = b - 1, dfE = dfA * dfB;
    var msA = ssA / dfA, msB = ssB / dfB, msE = ssE / dfE;
    var FA = msA / msE, FB = msB / msE;
    var pA = 1 - fCdf(FA, dfA, dfE), pB = 1 - fCdf(FB, dfB, dfE);
    var st = { ssA: ssA, ssB: ssB, ssError: ssE, ssTotal: ssT, dfA: dfA, dfB: dfB, dfError: dfE,
      FA: FA, FB: FB, pA: pA, pB: pB };
    return {
      title: "二元配置分散分析（繰り返しなし）", stat: st,
      display: [{ caption: "分散分析表", headers: ["変動要因", "平方和", "自由度", "平均平方", "F値", "p値"], rows: [
        ["因子A（行）", ssA, dfA, msA, FA, pA],
        ["因子B（列）", ssB, dfB, msB, FB, pB],
        ["誤差", ssE, dfE, msE, "", ""],
        ["全体", ssT, N - 1, "", "", ""]
      ] }]
    };
  }

  /* ================= 18b. 二元配置分散分析（繰り返しあり） ================= */
  // cells: cells[i][j] = 観測値の配列（全セル同数のバランス型のみ）
  function anovaTwoWayRep(cells) {
    var a = cells.length, b = cells[0].length, i, j, r;
    if (a < 2 || b < 2) throw new Error("行・列とも2水準以上必要です");
    var c = cells[0][0].length;
    if (c < 2) throw new Error("繰り返しありには各セル2件以上必要です");
    for (i = 0; i < a; i++) for (j = 0; j < b; j++) {
      if (cells[i][j].length !== c) throw new Error("全セルの繰り返し数がそろったデータにしてください");
    }
    var N = a * b * c, grand = 0;
    var cellMean = cells.map(function (row) { return row.map(mean); });
    for (i = 0; i < a; i++) for (j = 0; j < b; j++) grand += sum(cells[i][j]);
    grand /= N;
    var rowMean = cellMean.map(mean);
    var colMean = [];
    for (j = 0; j < b; j++) {
      var s = 0;
      for (i = 0; i < a; i++) s += cellMean[i][j];
      colMean.push(s / a);
    }
    var ssA = 0, ssB = 0, ssAB = 0, ssE = 0, ssT = 0;
    for (i = 0; i < a; i++) ssA += b * c * Math.pow(rowMean[i] - grand, 2);
    for (j = 0; j < b; j++) ssB += a * c * Math.pow(colMean[j] - grand, 2);
    for (i = 0; i < a; i++) for (j = 0; j < b; j++) {
      ssAB += c * Math.pow(cellMean[i][j] - rowMean[i] - colMean[j] + grand, 2);
      for (r = 0; r < c; r++) {
        ssE += Math.pow(cells[i][j][r] - cellMean[i][j], 2);
        ssT += Math.pow(cells[i][j][r] - grand, 2);
      }
    }
    var dfA = a - 1, dfB = b - 1, dfAB = dfA * dfB, dfE = a * b * (c - 1);
    var msA = ssA / dfA, msB = ssB / dfB, msAB = ssAB / dfAB, msE = ssE / dfE;
    var FA = msA / msE, FB = msB / msE, FAB = msAB / msE;
    var st = { ssA: ssA, ssB: ssB, ssAB: ssAB, ssError: ssE, ssTotal: ssT,
      dfA: dfA, dfB: dfB, dfAB: dfAB, dfError: dfE, FA: FA, FB: FB, FAB: FAB,
      pA: 1 - fCdf(FA, dfA, dfE), pB: 1 - fCdf(FB, dfB, dfE), pAB: 1 - fCdf(FAB, dfAB, dfE) };
    return {
      title: "二元配置分散分析（繰り返しあり）", stat: st,
      display: [{ caption: "分散分析表", headers: ["変動要因", "平方和", "自由度", "平均平方", "F値", "p値"], rows: [
        ["因子A（行）", ssA, dfA, msA, FA, st.pA],
        ["因子B（列）", ssB, dfB, msB, FB, st.pB],
        ["交互作用 A×B", ssAB, dfAB, msAB, FAB, st.pAB],
        ["誤差", ssE, dfE, msE, "", ""],
        ["全体", ssT, N - 1, "", "", ""]
      ] }]
    };
  }

  /* ================= 20. 回帰分析（単回帰・重回帰） ================= */
  // y: 目的変数の配列, xCols: 説明変数の列の配列（1列なら単回帰）
  function regression(y, xCols, labels) {
    var yy = cleanNums(y), n = yy.length;
    var cols = xCols.map(cleanNums);
    cols.forEach(function (c) { if (c.length !== n) throw new Error("目的変数と説明変数の件数が一致しません"); });
    var k = cols.length, p = k + 1, i, j;
    labels = labels || cols.map(function (_, i2) { return "x" + (i2 + 1); });
    if (n <= p) throw new Error("データ件数が不足しています（n > 説明変数+1 が必要）");
    // 計画行列 X（第1列は切片）
    var X = [], XtX = [], XtY = [];
    for (i = 0; i < n; i++) {
      var row = [1];
      for (j = 0; j < k; j++) row.push(cols[j][i]);
      X.push(row);
    }
    var Xt = transpose(X);
    XtX = matMul(Xt, X);
    XtY = matMul(Xt, yy.map(function (v) { return [v]; })).map(function (r) { return r[0]; });
    var inv = matInverse(XtX);
    if (!inv) throw new Error("説明変数間に強い多重共線性があり、計算できません");
    var beta = inv.map(function (r) {
      return sum(r.map(function (v, j2) { return v * XtY[j2]; }));
    });
    var ybar = mean(yy), ssr = 0, sse = 0, sst = 0;
    for (i = 0; i < n; i++) {
      var fit = sum(X[i].map(function (v, j2) { return v * beta[j2]; }));
      ssr += Math.pow(fit - ybar, 2);
      sse += Math.pow(yy[i] - fit, 2);
      sst += Math.pow(yy[i] - ybar, 2);
    }
    var dfE = n - p, sigma2 = sse / dfE;
    var se = inv.map(function (r, i2) { return Math.sqrt(sigma2 * r[i2]); });
    var tvals = beta.map(function (bv, i2) { return bv / se[i2]; });
    var pvals = tvals.map(function (tv) { return 2 * (1 - tCdf(Math.abs(tv), dfE)); });
    var r2 = 1 - sse / sst;
    var adjR2 = 1 - (1 - r2) * (n - 1) / dfE;
    var F = (ssr / k) / sigma2, pF = 1 - fCdf(F, k, dfE);
    var names = ["切片"].concat(labels);
    var coefRows = names.map(function (nm, i2) {
      return [nm, beta[i2], se[i2], tvals[i2], pvals[i2]];
    });
    var st = { coefficients: beta, se: se, t: tvals, p: pvals, r2: r2, adjR2: adjR2,
      F: F, pF: pF, ssr: ssr, sse: sse, sst: sst, dfReg: k, dfError: dfE,
      sigma: Math.sqrt(sigma2), n: n };
    var regChart = null;
    if (k === 1) {
      var xs = cols[0], mnX = Math.min.apply(null, xs), mxX = Math.max.apply(null, xs);
      regChart = { type: "scatter", points: xs.map(function (v, ii) { return [v, yy[ii]]; }),
        line: [[mnX, beta[0] + beta[1] * mnX], [mxX, beta[0] + beta[1] * mxX]], label: "単回帰" };
    }
    return {
      title: k === 1 ? "単回帰分析" : "重回帰分析", stat: st, chart: regChart,
      display: [
        { caption: "係数", headers: ["変数", "係数", "標準誤差", "t値", "p値"], rows: coefRows },
        { caption: "モデルの要約", headers: ["項目", "値"], rows: [
          ["決定係数 R²", r2], ["調整済み R²", adjR2],
          ["残差標準誤差", Math.sqrt(sigma2)], ["観測数", n]
        ] },
        { caption: "分散分析表", headers: ["変動要因", "平方和", "自由度", "平均平方", "F値", "p値"], rows: [
          ["回帰", ssr, k, ssr / k, F, pF],
          ["残差", sse, dfE, sigma2, "", ""],
          ["全体", sst, n - 1, "", "", ""]
        ] }
      ]
    };
  }

  /* ================= 22. 固有値分解（対称行列、Jacobi 回転法） ================= */
  // 戻り値: { values: 固有値（降順）, vectors: 固有ベクトル（values と同順、各ベクトルは配列） }
  // 符号規約: 各固有ベクトルの最大絶対値要素が正になるよう統一する
  function jacobiEigen(Ain) {
    var n = Ain.length, i, j, p, q, iter;
    var A = Ain.map(function (r) { return r.slice(); });
    var V = [];
    for (i = 0; i < n; i++) {
      V.push([]);
      for (j = 0; j < n; j++) V[i].push(i === j ? 1 : 0);
    }
    for (iter = 0; iter < 100; iter++) {
      var off = 0;
      for (p = 0; p < n; p++) for (q = p + 1; q < n; q++) off += A[p][q] * A[p][q];
      if (Math.sqrt(off) < 1e-14) break;
      for (p = 0; p < n - 1; p++) {
        for (q = p + 1; q < n; q++) {
          if (Math.abs(A[p][q]) < 1e-300) continue;
          var tau = (A[q][q] - A[p][p]) / (2 * A[p][q]);
          var t = (tau >= 0 ? 1 : -1) / (Math.abs(tau) + Math.sqrt(1 + tau * tau));
          var c = 1 / Math.sqrt(1 + t * t), s = t * c;
          var app = A[p][p], aqq = A[q][q], apq = A[p][q], k, akp, akq;
          A[p][p] = app - t * apq;
          A[q][q] = aqq + t * apq;
          A[p][q] = 0; A[q][p] = 0;
          for (k = 0; k < n; k++) {
            if (k !== p && k !== q) {
              akp = A[k][p]; akq = A[k][q];
              A[k][p] = c * akp - s * akq; A[p][k] = A[k][p];
              A[k][q] = s * akp + c * akq; A[q][k] = A[k][q];
            }
          }
          for (k = 0; k < n; k++) {
            var vkp = V[k][p], vkq = V[k][q];
            V[k][p] = c * vkp - s * vkq;
            V[k][q] = s * vkp + c * vkq;
          }
        }
      }
    }
    var idx = [];
    for (i = 0; i < n; i++) idx.push(i);
    idx.sort(function (a, b) { return A[b][b] - A[a][a]; });
    var values = idx.map(function (ii) { return A[ii][ii]; });
    var vectors = idx.map(function (ii) {
      var v = V.map(function (row) { return row[ii]; });
      var mi = 0;
      for (j = 1; j < n; j++) if (Math.abs(v[j]) > Math.abs(v[mi])) mi = j;
      if (v[mi] < 0) v = v.map(function (x) { return -x; });
      return v;
    });
    return { values: values, vectors: vectors };
  }

  /* ================= 23. 主成分分析 ================= */
  // cols: 変数ごとの列配列。opts.standardize (既定 true) で相関行列ベースにする
  function pca(cols, labels, opts) {
    opts = opts || {};
    var standardize = opts.standardize !== false;
    var cs = pairedCols(cols), k = cs.length;
    if (k < 2) throw new Error("2列以上のデータが必要です");
    var n = cs[0].length;
    if (n < 3) throw new Error("データが3行以上必要です");
    labels = labels || cs.map(function (_, i) { return "変数" + (i + 1); });
    var means = cs.map(mean);
    var sds = cs.map(function (c) { return sd(c); });
    sds.forEach(function (s) { if (!(s > 0)) throw new Error("分散が0の変数があるため主成分分析できません"); });
    // 中心化（標準化ありなら z スコア、不偏標準偏差で割る）
    var Z = [], i, j, r;
    for (r = 0; r < n; r++) {
      var row = [];
      for (j = 0; j < k; j++) {
        var v = cs[j][r] - means[j];
        if (standardize) v /= sds[j];
        row.push(v);
      }
      Z.push(row);
    }
    // 分散共分散行列（標準化時は相関行列）: Z'Z / (n-1)
    var M = [];
    for (i = 0; i < k; i++) {
      M.push([]);
      for (j = 0; j < k; j++) {
        var s = 0;
        for (r = 0; r < n; r++) s += Z[r][i] * Z[r][j];
        M[i].push(s / (n - 1));
      }
    }
    var eig = jacobiEigen(M);
    var total = sum(eig.values);
    if (!(total > 0)) throw new Error("全分散が0のため主成分分析できません");
    var ratios = eig.values.map(function (v) { return v / total; });
    var cum = [], acc = 0;
    ratios.forEach(function (v) { acc += v; cum.push(acc); });
    // 主成分負荷量 = 固有ベクトル × sqrt(固有値)
    var loadings = [], scores = [];
    for (i = 0; i < k; i++) {
      loadings.push([]);
      for (j = 0; j < k; j++) loadings[i].push(eig.vectors[j][i] * Math.sqrt(Math.max(eig.values[j], 0)));
    }
    for (r = 0; r < n; r++) {
      var srow = [];
      for (j = 0; j < k; j++) {
        var sv = 0;
        for (i = 0; i < k; i++) sv += Z[r][i] * eig.vectors[j][i];
        srow.push(sv);
      }
      scores.push(srow);
    }
    var pcNames = eig.values.map(function (_, j2) { return "第" + (j2 + 1) + "主成分"; });
    var st = { eigenvalues: eig.values, ratios: ratios, cumRatios: cum,
      loadings: loadings, components: eig.vectors, scores: scores,
      means: means, sds: sds, standardized: standardize, n: n };
    return {
      title: "主成分分析", stat: st,
      display: [
        { caption: "固有値と寄与率（" + (standardize ? "相関行列ベース（標準化あり）" : "分散共分散行列ベース（標準化なし）") + "、n=" + n + "）",
          headers: ["主成分", "固有値", "寄与率", "累積寄与率"],
          rows: pcNames.map(function (nm, j2) { return [nm, eig.values[j2], ratios[j2], cum[j2]]; }) },
        { caption: "主成分負荷量",
          headers: ["変数"].concat(pcNames),
          rows: labels.map(function (lb, i2) { return [lb].concat(loadings[i2]); }) },
        { caption: "固有ベクトル（主成分係数）",
          headers: ["変数"].concat(pcNames),
          rows: labels.map(function (lb, i2) {
            return [lb].concat(eig.vectors.map(function (v) { return v[i2]; }));
          }) },
        { caption: "主成分スコア",
          headers: ["観測"].concat(pcNames),
          rows: scores.map(function (sr, r2) { return ["観測" + (r2 + 1)].concat(sr); }) }
      ],
      notes: ["主成分負荷量は「固有ベクトル × √固有値」で定義します（標準化ありの場合、各変数と主成分との相関係数に一致します）。",
        "固有ベクトルの符号は、最大絶対値の要素が正になるよう統一しています。",
        "標準化は不偏標準偏差（分母 n−1）で行います。"],
      chart: { type: "scree", values: eig.values, label: "スクリープロット" }
    };
  }

  /* ================= 24. 階層クラスター分析 ================= */
  // cols: 変数ごとの列配列（行=観測）。opts: {method, standardize, nClusters}
  function hierarchicalCluster(cols, labels, opts) {
    opts = opts || {};
    var method = opts.method || "ward";
    if (["ward", "single", "complete", "average"].indexOf(method) < 0) {
      throw new Error("連結法の指定が不正です");
    }
    var standardize = opts.standardize !== false;
    var cs = pairedCols(cols), k = cs.length;
    if (k < 1) throw new Error("データが必要です");
    var n = cs[0].length;
    if (n < 3) throw new Error("データが3行以上必要です");
    var nClusters = opts.nClusters || 3;
    if (nClusters < 1 || nClusters > n) throw new Error("クラスター数は1〜" + n + " の範囲で指定してください");
    var means = cs.map(mean), sds = cs.map(function (c) { return sd(c); });
    if (standardize) sds.forEach(function (s) { if (!(s > 0)) throw new Error("分散が0の変数があるため標準化できません"); });
    // 観測 × 変数 の行列
    var X = [], r, j;
    for (r = 0; r < n; r++) {
      var row = [];
      for (j = 0; j < k; j++) {
        var v = cs[j][r] - (standardize ? means[j] : 0);
        if (standardize) v /= sds[j];
        row.push(v);
      }
      X.push(row);
    }
    function euclid(a, b) {
      var s = 0;
      for (var t = 0; t < k; t++) s += Math.pow(X[a][t] - X[b][t], 2);
      return Math.sqrt(s);
    }
    function clusterDist(A, B) {
      var i2, j2;
      if (method === "ward") {
        var ca = new Array(k).fill(0), cb = new Array(k).fill(0);
        A.members.forEach(function (m) { for (var t = 0; t < k; t++) ca[t] += X[m][t] / A.members.length; });
        B.members.forEach(function (m) { for (var t = 0; t < k; t++) cb[t] += X[m][t] / B.members.length; });
        var ss = 0;
        for (var t2 = 0; t2 < k; t2++) ss += Math.pow(ca[t2] - cb[t2], 2);
        var na = A.members.length, nb = B.members.length;
        return Math.sqrt(2 * na * nb / (na + nb) * ss);
      }
      if (method === "single") {
        var mn = Infinity;
        A.members.forEach(function (a) { B.members.forEach(function (b) { mn = Math.min(mn, euclid(a, b)); }); });
        return mn;
      }
      if (method === "complete") {
        var mx = 0;
        A.members.forEach(function (a) { B.members.forEach(function (b) { mx = Math.max(mx, euclid(a, b)); }); });
        return mx;
      }
      // average (UPGMA): 全ペア距離の平均
      var tot = 0;
      A.members.forEach(function (a) { B.members.forEach(function (b) { tot += euclid(a, b); }); });
      return tot / (A.members.length * B.members.length);
    }
    function memberLabel(members) {
      return members.map(function (m) { return "観測" + (m + 1); }).join(", ");
    }
    var clusters = X.map(function (_, i) { return { id: i, members: [i] }; });
    var merges = [];
    var assignment = null;
    function snapshot() {
      var sorted = clusters.slice().sort(function (a, b) {
        return Math.min.apply(null, a.members) - Math.min.apply(null, b.members);
      });
      var out = new Array(n);
      sorted.forEach(function (c, idx) { c.members.forEach(function (m) { out[m] = idx + 1; }); });
      return out;
    }
    if (clusters.length === nClusters) assignment = snapshot();
    var step = 0;
    while (clusters.length > 1) {
      var bi = -1, bj = -1, bd = Infinity, i3, j3, d;
      for (i3 = 0; i3 < clusters.length; i3++) {
        for (j3 = i3 + 1; j3 < clusters.length; j3++) {
          d = clusterDist(clusters[i3], clusters[j3]);
          if (d < bd - 1e-12) { bd = d; bi = i3; bj = j3; }
        }
      }
      step++;
      var A2 = clusters[bi], B2 = clusters[bj];
      var merged = { id: n + step - 1, members: A2.members.concat(B2.members).sort(function (a, b) { return a - b; }) };
      merges.push({ step: step, a: A2.members.slice(), b: B2.members.slice(),
        distance: bd, size: merged.members.length, members: merged.members.slice() });
      clusters = clusters.filter(function (_, idx) { return idx !== bi && idx !== bj; });
      clusters.push(merged);
      if (clusters.length === nClusters) assignment = snapshot();
    }
    var methodName = { ward: "ウォード法", single: "最短距離法", complete: "最長距離法", average: "群平均法" }[method];
    var st = { merges: merges, assignment: assignment, method: method,
      standardized: standardize, nClusters: nClusters, n: n };
    return {
      title: "階層クラスター分析", stat: st,
      display: [
        { caption: "併合過程（" + methodName + "、ユークリッド距離" + (standardize ? "、標準化あり" : "") + "）",
          headers: ["ステップ", "併合したクラスター1", "併合したクラスター2", "距離（高さ）", "新クラスターの要素数"],
          rows: merges.map(function (mg) {
            return [mg.step, memberLabel(mg.a), memberLabel(mg.b), mg.distance, mg.size];
          }) },
        { caption: "各観測の所属クラスター（クラスター数 = " + nClusters + "）",
          headers: ["観測", "所属クラスター"],
          rows: assignment.map(function (c, i2) { return ["観測" + (i2 + 1), c]; }) }
      ],
      notes: ["ウォード法の高さは √（2 × 群内平方和の増加量）で、scipy の linkage（method='ward'）と同じ定義です。"]
    };
  }

  /* ================= 25. 二項ロジスティック回帰 ================= */
  function logisticRegression(y, xCols, labels) {
    var yy = cleanNums(y), n = yy.length;
    var cols = xCols.map(cleanNums);
    cols.forEach(function (c) { if (c.length !== n) throw new Error("目的変数と説明変数の件数が一致しません"); });
    yy.forEach(function (v) {
      if (v !== 0 && v !== 1) throw new Error("目的変数 y は 0/1 の2値データにしてください（0/1以外の値 " + v + " が含まれています）");
    });
    var k = cols.length, p = k + 1, i, j;
    labels = labels || cols.map(function (_, i2) { return "x" + (i2 + 1); });
    if (n <= p) throw new Error("データ件数が不足しています");
    var nPos = sum(yy);
    if (nPos === 0 || nPos === n) throw new Error("目的変数 y がすべて同じ値のため推定できません");
    var X = [];
    for (i = 0; i < n; i++) {
      var row = [1];
      for (j = 0; j < k; j++) row.push(cols[j][i]);
      X.push(row);
    }
    function logLik(beta) {
      var ll = 0;
      for (var ii = 0; ii < n; ii++) {
        var eta = 0;
        for (var jj = 0; jj < p; jj++) eta += X[ii][jj] * beta[jj];
        var pr = 1 / (1 + Math.exp(-eta));
        pr = Math.min(1 - 1e-12, Math.max(1e-12, pr));
        ll += yy[ii] * Math.log(pr) + (1 - yy[ii]) * Math.log(1 - pr);
      }
      return ll;
    }
    // IRLS（ニュートン法）
    var beta = new Array(p).fill(0), converged = false, iterCount = 0;
    var MAXIT = 100;
    for (var iter = 0; iter < MAXIT; iter++) {
      iterCount = iter + 1;
      var XtWX = [], grad = new Array(p).fill(0), r2, c2;
      for (r2 = 0; r2 < p; r2++) { XtWX.push(new Array(p).fill(0)); }
      for (i = 0; i < n; i++) {
        var eta2 = 0;
        for (j = 0; j < p; j++) eta2 += X[i][j] * beta[j];
        var pr2 = 1 / (1 + Math.exp(-eta2));
        var w = Math.max(pr2 * (1 - pr2), 1e-12);
        for (r2 = 0; r2 < p; r2++) {
          grad[r2] += X[i][r2] * (yy[i] - pr2);
          for (c2 = 0; c2 < p; c2++) XtWX[r2][c2] += X[i][r2] * w * X[i][c2];
        }
      }
      var invW = matInverse(XtWX);
      if (!invW) throw new Error("推定が発散しました（完全分離や強い多重共線性の可能性があります）");
      var delta = invW.map(function (rw) {
        return sum(rw.map(function (v, jj) { return v * grad[jj]; }));
      });
      var maxDelta = 0;
      for (j = 0; j < p; j++) {
        beta[j] += delta[j];
        maxDelta = Math.max(maxDelta, Math.abs(delta[j]));
        if (!isFinite(beta[j]) || Math.abs(beta[j]) > 50) {
          throw new Error("推定が発散しました（完全分離の可能性があります：説明変数で y を完全に分けられるデータでは有限の推定値が存在しません）");
        }
      }
      if (maxDelta < 1e-8) { converged = true; break; }
    }
    if (!converged) throw new Error("推定が収束しませんでした（完全分離の可能性があります）");
    var ll = logLik(beta);
    // 最終の情報行列から標準誤差
    var XtWXf = [], ii2, jj2;
    for (ii2 = 0; ii2 < p; ii2++) XtWXf.push(new Array(p).fill(0));
    var probs = [];
    for (i = 0; i < n; i++) {
      var eta3 = 0;
      for (j = 0; j < p; j++) eta3 += X[i][j] * beta[j];
      var pr3 = 1 / (1 + Math.exp(-eta3));
      probs.push(pr3);
      var wf = Math.max(pr3 * (1 - pr3), 1e-12);
      for (ii2 = 0; ii2 < p; ii2++) for (jj2 = 0; jj2 < p; jj2++) XtWXf[ii2][jj2] += X[i][ii2] * wf * X[i][jj2];
    }
    var cov = matInverse(XtWXf);
    if (!cov) throw new Error("標準誤差を計算できませんでした");
    var se = cov.map(function (rw, i3) { return Math.sqrt(Math.max(rw[i3], 0)); });
    var z = beta.map(function (bv, i3) { return bv / se[i3]; });
    var pv = z.map(function (zv) { return 2 * (1 - normCdf(Math.abs(zv))); });
    var zc = normPpf(0.975);
    var odds = beta.map(function (bv) { return Math.exp(bv); });
    var oddsLo = beta.map(function (bv, i3) { return Math.exp(bv - zc * se[i3]); });
    var oddsHi = beta.map(function (bv, i3) { return Math.exp(bv + zc * se[i3]); });
    var pbar = nPos / n;
    var llNull = nPos * Math.log(pbar) + (n - nPos) * Math.log(1 - pbar);
    var pseudoR2 = 1 - ll / llNull;
    var aic = 2 * p - 2 * ll;
    var tp = 0, fp = 0, tn = 0, fn = 0;
    for (i = 0; i < n; i++) {
      var pred = probs[i] >= 0.5 ? 1 : 0;
      if (pred === 1 && yy[i] === 1) tp++;
      else if (pred === 1) fp++;
      else if (yy[i] === 1) fn++;
      else tn++;
    }
    var accuracy = (tp + tn) / n;
    var names = ["切片"].concat(labels);
    var st = { coefficients: beta, se: se, z: z, p: pv, oddsRatio: odds,
      oddsLower: oddsLo, oddsUpper: oddsHi, logLik: ll, logLikNull: llNull,
      pseudoR2: pseudoR2, aic: aic, accuracy: accuracy, probs: probs,
      confusion: { tp: tp, fp: fp, tn: tn, fn: fn }, n: n, iterations: iterCount };
    return {
      title: "二項ロジスティック回帰", stat: st,
      display: [
        { caption: "係数（IRLS、反復 " + iterCount + " 回で収束）",
          headers: ["変数", "係数", "標準誤差", "z値", "p値", "オッズ比", "オッズ比95%CI下限", "オッズ比95%CI上限"],
          rows: names.map(function (nm, i3) {
            return [nm, beta[i3], se[i3], z[i3], pv[i3], odds[i3], oddsLo[i3], oddsHi[i3]];
          }) },
        { caption: "モデルの要約", headers: ["項目", "値"], rows: [
          ["対数尤度", ll], ["null対数尤度（切片のみ）", llNull],
          ["McFadden 疑似R²", pseudoR2], ["AIC", aic], ["観測数", n]
        ] },
        { caption: "分類表（閾値 0.5）", headers: ["実績 ＼ 予測", "予測 0", "予測 1"], rows: [
          ["実績 0", tn, fp],
          ["実績 1", fn, tp],
          ["正解率", accuracy, ""]
        ] }
      ],
      notes: ["p値は標準正規分布に基づく Wald 検定です。オッズ比の95%CI は exp(係数 ± 1.96×標準誤差) です。"]
    };
  }

  /* ================= 21. Xbar-R 管理図用統計量 ================= */
  var XR_CONST = { // サブグループサイズごとの定数（A2, D3, D4）
    2: [1.880, 0, 3.267], 3: [1.023, 0, 2.574], 4: [0.729, 0, 2.282],
    5: [0.577, 0, 2.114], 6: [0.483, 0, 2.004], 7: [0.419, 0.076, 1.924],
    8: [0.373, 0.136, 1.864], 9: [0.337, 0.184, 1.816], 10: [0.308, 0.223, 1.777]
  };
  function xbarR(subgroups) {
    var subs = subgroups.map(cleanNums);
    if (subs.length < 2) throw new Error("サブグループが2つ以上必要です");
    var n = subs[0].length;
    if (n < 2 || n > 10) throw new Error("サブグループサイズは2〜10に対応しています");
    subs.forEach(function (s) { if (s.length !== n) throw new Error("全サブグループのサイズをそろえてください"); });
    var means = subs.map(mean);
    var ranges = subs.map(function (s) { return Math.max.apply(null, s) - Math.min.apply(null, s); });
    var xbarbar = mean(means), rbar = mean(ranges);
    var cst = XR_CONST[n];
    var st = {
      subgroupMeans: means, ranges: ranges, xbarbar: xbarbar, rbar: rbar, size: n,
      xUcl: xbarbar + cst[0] * rbar, xLcl: xbarbar - cst[0] * rbar, xCl: xbarbar,
      rUcl: cst[2] * rbar, rLcl: cst[1] * rbar, rCl: rbar, A2: cst[0], D3: cst[1], D4: cst[2]
    };
    var rows = subs.map(function (_, i) {
      return ["サブグループ" + (i + 1), means[i], ranges[i],
        (means[i] > st.xUcl || means[i] < st.xLcl) ? "Xbar 管理外" : "",
        ranges[i] > st.rUcl ? "R 管理外" : ""];
    });
    return {
      title: "Xbar-R 管理図", stat: st,
      display: [
        { caption: "サブグループ統計量（サイズ n=" + n + "）",
          headers: ["サブグループ", "平均 (Xbar)", "範囲 (R)", "判定1", "判定2"], rows: rows },
        { caption: "管理限界", headers: ["管理図", "中心線", "上方管理限界", "下方管理限界"], rows: [
          ["Xbar 管理図", st.xCl, st.xUcl, st.xLcl],
          ["R 管理図", st.rCl, st.rUcl, st.rLcl]
        ] }
      ],
      notes: ["管理限界の係数: A2=" + cst[0] + ", D3=" + cst[1] + ", D4=" + cst[2]],
      chart: { type: "control", series: means, center: xbarbar, ucl: st.xUcl, lcl: st.xLcl, label: "Xbar 管理図" }
    };
  }


  /* ================= v3 共通ヘルパー ================= */
  function chi2Sf(x, df) { return gammaQ(df / 2, x / 2); }
  function binomCdfLE(k, n, p) { // P(X <= k), X~Bin(n,p)
    if (k < 0) return 0;
    if (k >= n) return 1;
    return betainc(1 - p, n - k, k + 1);
  }
  function binomSfGE(k, n, p) { // P(X >= k)
    if (k <= 0) return 1;
    if (k > n) return 0;
    return betainc(p, k, n - k + 1);
  }
  // OLS: X は切片込みの計画行列
  function solveOLS(yy, X) {
    var n = yy.length, p = X[0].length, i, j;
    var Xt = transpose(X);
    var XtX = matMul(Xt, X);
    var inv = matInverse(XtX);
    if (!inv) throw new Error("多重共線性のため計算できません");
    var XtY = matMul(Xt, yy.map(function (v) { return [v]; })).map(function (r) { return r[0]; });
    var beta = inv.map(function (r) { return sum(r.map(function (v, jj) { return v * XtY[jj]; })); });
    var ybar = mean(yy), sse = 0, sst = 0;
    var fitted = yy.map(function (_, ii) {
      var f = sum(X[ii].map(function (v, jj) { return v * beta[jj]; }));
      sse += (yy[ii] - f) * (yy[ii] - f);
      sst += (yy[ii] - ybar) * (yy[ii] - ybar);
      return f;
    });
    var dfE = n - p;
    var sigma2 = dfE > 0 ? sse / dfE : NaN;
    var se = inv.map(function (r, ii) { return Math.sqrt(Math.max(sigma2 * r[ii], 0)); });
    var tv = beta.map(function (b, ii) { return se[ii] > 0 ? b / se[ii] : NaN; });
    var pv = tv.map(function (t) { return isFinite(t) ? 2 * (1 - tCdf(Math.abs(t), dfE)) : NaN; });
    return { beta: beta, se: se, t: tv, p: pv, fitted: fitted, sse: sse, sst: sst,
      r2: sst > 0 ? 1 - sse / sst : NaN, sigma2: sigma2,
      cov: inv.map(function (r) { return r.map(function (v) { return v * sigma2; }); }),
      dfE: dfE, n: n };
  }

  /* ================= v3-A1. Xbar-s 管理図 ================= */
  var XS_CONST = { // n: [A3, B3, B4]
    2: [2.659, 0, 3.267], 3: [1.954, 0, 2.568], 4: [1.628, 0, 2.266],
    5: [1.427, 0, 2.089], 6: [1.287, 0.030, 1.970], 7: [1.182, 0.118, 1.882],
    8: [1.099, 0.185, 1.815], 9: [1.032, 0.239, 1.761], 10: [0.975, 0.284, 1.716]
  };
  function xbarS(subgroups) {
    var subs = subgroups.map(cleanNums);
    if (subs.length < 2) throw new Error("サブグループが2つ以上必要です");
    var n = subs[0].length;
    if (n < 2 || n > 10) throw new Error("サブグループサイズは2〜10に対応しています");
    subs.forEach(function (s) { if (s.length !== n) throw new Error("全サブグループのサイズをそろえてください"); });
    var means = subs.map(mean);
    var sds = subs.map(function (s) { return sd(s); });
    var xbarbar = mean(means), sbar = mean(sds);
    var cst = XS_CONST[n];
    var st = { subgroupMeans: means, subgroupSds: sds, xbarbar: xbarbar, sbar: sbar, size: n,
      xUcl: xbarbar + cst[0] * sbar, xLcl: xbarbar - cst[0] * sbar, xCl: xbarbar,
      sUcl: cst[2] * sbar, sLcl: cst[1] * sbar, sCl: sbar, A3: cst[0], B3: cst[1], B4: cst[2] };
    var rows = subs.map(function (_, i) {
      return ["サブグループ" + (i + 1), means[i], sds[i],
        (means[i] > st.xUcl || means[i] < st.xLcl) ? "Xbar 管理外" : "",
        (sds[i] > st.sUcl || sds[i] < st.sLcl) ? "s 管理外" : ""];
    });
    return { title: "Xbar-s 管理図", stat: st,
      display: [
        { caption: "サブグループ統計量（サイズ n=" + n + "）",
          headers: ["サブグループ", "平均 (Xbar)", "標準偏差 (s)", "判定1", "判定2"], rows: rows },
        { caption: "管理限界", headers: ["管理図", "中心線", "上方管理限界", "下方管理限界"], rows: [
          ["Xbar 管理図", st.xCl, st.xUcl, st.xLcl],
          ["s 管理図", st.sCl, st.sUcl, st.sLcl] ] }
      ],
      notes: ["管理限界の係数: A3=" + cst[0] + ", B3=" + cst[1] + ", B4=" + cst[2]],
      chart: { type: "control", series: means, center: st.xCl, ucl: st.xUcl, lcl: st.xLcl,
        label: "Xbar 管理図" } };
  }

  /* ================= v3-A2. p / np / c / u 管理図 ================= */
  function pChart(ns, defects) {
    var nn = cleanNums(ns), dd = cleanNums(defects);
    if (nn.length !== dd.length || nn.length < 2) throw new Error("サブグループサイズと不良数の件数が一致し、2件以上必要です");
    var pbar = sum(dd) / sum(nn);
    var rows = nn.map(function (n, i) {
      var p = dd[i] / n, se = Math.sqrt(pbar * (1 - pbar) / n);
      var u = Math.min(1, pbar + 3 * se), l = Math.max(0, pbar - 3 * se);
      return ["サブグループ" + (i + 1), n, dd[i], p, u, l, (p > u || p < l) ? "管理外" : ""];
    });
    var st = { pbar: pbar, props: dd.map(function (d, i) { return d / nn[i]; }),
      ucl: rows.map(function (r) { return r[4]; }), lcl: rows.map(function (r) { return r[5]; }) };
    return { title: "p 管理図", stat: st, display: [
      { caption: "サブグループ別不良率と管理限界（中心線 p̄=" + pbar.toPrecision(4) + "）",
        headers: ["サブグループ", "サイズ n", "不良数", "不良率 p", "上方管理限界", "下方管理限界", "判定"], rows: rows } ],
      notes: ["管理限界はサブグループサイズごとに p̄ ± 3√(p̄(1−p̄)/n) で計算します（下限は0で切り取ります）。"],
      chart: { type: "controlVar", series: st.props, center: pbar, ucl: st.ucl, lcl: st.lcl, label: "p 管理図" } };
  }
  function npChart(ns, defects) {
    var nn = cleanNums(ns), dd = cleanNums(defects);
    if (nn.length !== dd.length || nn.length < 2) throw new Error("2件以上のデータが必要です");
    var n0 = nn[0];
    nn.forEach(function (v) { if (v !== n0) throw new Error("np管理図はサブグループサイズが一定のデータ用です"); });
    var pbar = sum(dd) / sum(nn), center = n0 * pbar;
    var half = 3 * Math.sqrt(center * (1 - pbar));
    var ucl = center + half, lcl = Math.max(0, center - half);
    var rows = dd.map(function (d, i) {
      return ["サブグループ" + (i + 1), d, (d > ucl || d < lcl) ? "管理外" : ""];
    });
    var st = { npbar: center, pbar: pbar, ucl: ucl, lcl: lcl, size: n0 };
    return { title: "np 管理図", stat: st, display: [
      { caption: "不良数（サブグループサイズ n=" + n0 + "、中心線 np̄=" + center.toPrecision(4) + "）",
        headers: ["サブグループ", "不良数", "判定"], rows: rows },
      { caption: "管理限界", headers: ["中心線", "上方管理限界", "下方管理限界"], rows: [[center, ucl, lcl]] } ],
      notes: ["管理限界は np̄ ± 3√(np̄(1−p̄)) です（下限は0で切り取ります）。"],
      chart: { type: "control", series: dd, center: center, ucl: ucl, lcl: lcl, label: "np 管理図" } };
  }
  function cChart(counts) {
    var cc = cleanNums(counts);
    if (cc.length < 2) throw new Error("2件以上のデータが必要です");
    var cbar = mean(cc), half = 3 * Math.sqrt(cbar);
    var ucl = cbar + half, lcl = Math.max(0, cbar - half);
    var rows = cc.map(function (c, i) {
      return ["サブグループ" + (i + 1), c, (c > ucl || c < lcl) ? "管理外" : ""];
    });
    var st = { cbar: cbar, ucl: ucl, lcl: lcl };
    return { title: "c 管理図", stat: st, display: [
      { caption: "欠陥数（中心線 c̄=" + cbar.toPrecision(4) + "）",
        headers: ["サブグループ", "欠陥数", "判定"], rows: rows },
      { caption: "管理限界", headers: ["中心線", "上方管理限界", "下方管理限界"], rows: [[cbar, ucl, lcl]] } ],
      notes: ["管理限界は c̄ ± 3√c̄ です（下限は0で切り取ります）。検査範囲が一定の場合に使います。"],
      chart: { type: "control", series: cc, center: cbar, ucl: ucl, lcl: lcl, label: "c 管理図" } };
  }
  function uChart(ns, defects) {
    var nn = cleanNums(ns), dd = cleanNums(defects);
    if (nn.length !== dd.length || nn.length < 2) throw new Error("検査量と欠陥数の件数が一致し、2件以上必要です");
    var ubar = sum(dd) / sum(nn);
    var rows = nn.map(function (n, i) {
      var u = dd[i] / n, se = Math.sqrt(ubar / n);
      var ucl = ubar + 3 * se, lcl = Math.max(0, ubar - 3 * se);
      return ["サブグループ" + (i + 1), n, dd[i], u, ucl, lcl, (u > ucl || u < lcl) ? "管理外" : ""];
    });
    var st = { ubar: ubar, rates: dd.map(function (d, i) { return d / nn[i]; }),
      ucl: rows.map(function (r) { return r[4]; }), lcl: rows.map(function (r) { return r[5]; }) };
    return { title: "u 管理図", stat: st, display: [
      { caption: "単位あたり欠陥数と管理限界（中心線 ū=" + ubar.toPrecision(4) + "）",
        headers: ["サブグループ", "検査量 n", "欠陥数", "u", "上方管理限界", "下方管理限界", "判定"], rows: rows } ],
      notes: ["管理限界はサブグループごとに ū ± 3√(ū/n) で計算します（下限は0で切り取ります）。"],
      chart: { type: "controlVar", series: st.rates, center: ubar, ucl: st.ucl, lcl: st.lcl, label: "u 管理図" } };
  }

  /* ================= v3-A3. 母分散の推定・検定 ================= */
  function varianceCI(data, conf) {
    conf = conf || 0.95;
    var a = cleanNums(data), n = a.length;
    if (n < 2) throw new Error("データが2件以上必要です");
    var s2 = variance(a), df = n - 1, alpha = 1 - conf;
    var lo = df * s2 / chi2Ppf(1 - alpha / 2, df);
    var hi = df * s2 / chi2Ppf(alpha / 2, df);
    var st = { variance: s2, sd: Math.sqrt(s2), varLower: lo, varUpper: hi,
      sdLower: Math.sqrt(lo), sdUpper: Math.sqrt(hi), n: n, conf: conf };
    return { title: "母分散の推定（信頼区間）", stat: st, display: [
      { caption: "母分散の " + Math.round(conf * 100) + "% 信頼区間（カイ二乗分布、n=" + n + "）",
        headers: ["項目", "推定値", "下限", "上限"], rows: [
          ["母分散 σ²", s2, lo, hi],
          ["母標準偏差 σ", Math.sqrt(s2), Math.sqrt(lo), Math.sqrt(hi)] ] } ],
      notes: ["区間は (n−1)s²/χ² を用いて計算します。正規母集団を仮定します。"] };
  }
  function varianceTest(data, sigma0sq, alternative) {
    alternative = alternative || "two-sided";
    var a = cleanNums(data), n = a.length;
    if (n < 2) throw new Error("データが2件以上必要です");
    if (!(sigma0sq > 0)) throw new Error("基準値 σ0² は正の値にしてください");
    var s2 = variance(a), df = n - 1;
    var stat = df * s2 / sigma0sq;
    var cdf = chi2Cdf(stat, df), p;
    if (alternative === "greater") p = 1 - cdf;
    else if (alternative === "less") p = cdf;
    else p = 2 * Math.min(cdf, 1 - cdf);
    var st = { statistic: stat, df: df, p: p, variance: s2, sigma0sq: sigma0sq, n: n };
    return { title: "母分散の検定（カイ二乗検定）", stat: st, display: [
      { caption: "検定結果（H0: σ² = " + sigma0sq + "、n=" + n + "）",
        headers: ["標本分散", "カイ二乗統計量", "自由度", "p値"], rows: [[s2, stat, df, p]] } ],
      notes: ["統計量は (n−1)s²/σ0² で、カイ二乗分布に従います。正規母集団を仮定します。"] };
  }

  /* ================= v3-A4. 母比率の推定・検定 ================= */
  function readBinary(data, what) {
    var a = cleanNums(data);
    if (a.length < 2) throw new Error("データが2件以上必要です");
    a.forEach(function (v) { if (v !== 0 && v !== 1) throw new Error(what + "は 0/1 データにしてください（値 " + v + " が含まれています）"); });
    return a;
  }
  function wilsonInterval(x, n, conf) {
    var z = normPpf(1 - (1 - conf) / 2), ph = x / n;
    var den = 1 + z * z / n;
    var center = (ph + z * z / (2 * n)) / den;
    var half = z * Math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / den;
    return [center - half, center + half];
  }
  function betaPpf(p, aa, bb) {
    if (p <= 0) return 0; if (p >= 1) return 1;
    var lo = 0, hi = 1, mid, i;
    for (i = 0; i < 100; i++) {
      mid = (lo + hi) / 2;
      if (betainc(mid, aa, bb) < p) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }
  function proportionCI(data, conf) {
    conf = conf || 0.95;
    var a = readBinary(data, "母比率の推定の入力");
    var n = a.length, x = sum(a), ph = x / n, alpha = 1 - conf;
    var w = wilsonInterval(x, n, conf);
    var z = normPpf(1 - alpha / 2);
    var seW = Math.sqrt(ph * (1 - ph) / n);
    var wald = [Math.max(0, ph - z * seW), Math.min(1, ph + z * seW)];
    var cpLo = x === 0 ? 0 : betaPpf(alpha / 2, x, n - x + 1);
    var cpHi = x === n ? 1 : betaPpf(1 - alpha / 2, x + 1, n - x);
    var st = { x: x, n: n, phat: ph, wilsonLower: w[0], wilsonUpper: w[1],
      waldLower: wald[0], waldUpper: wald[1], cpLower: cpLo, cpUpper: cpHi, conf: conf };
    return { title: "母比率の推定（信頼区間）", stat: st, display: [
      { caption: "母比率の " + Math.round(conf * 100) + "% 信頼区間（成功 " + x + " / n=" + n + "、標本比率 " + ph.toPrecision(4) + "）",
        headers: ["方法", "下限", "上限"], rows: [
          ["Wilson score 区間（主）", w[0], w[1]],
          ["Wald 区間（正規近似）", wald[0], wald[1]],
          ["Clopper-Pearson 区間（正確）", cpLo, cpHi] ] } ],
      notes: ["主区間は Wilson score 区間です。小標本や端の比率でも Wald 区間より安定します。"] };
  }
  function proportionTest(data, p0, alternative) {
    alternative = alternative || "two-sided";
    var a = readBinary(data, "母比率の検定の入力");
    var n = a.length, x = sum(a), ph = x / n;
    if (!(p0 > 0 && p0 < 1)) throw new Error("基準値 p0 は 0〜1 の間にしてください");
    var seP = (ph > 0 && ph < 1) ? Math.sqrt(ph * (1 - ph) / n) : Math.sqrt(p0 * (1 - p0) / n);
    var z = (ph - p0) / seP;
    var p;
    if (alternative === "greater") p = 1 - normCdf(z);
    else if (alternative === "less") p = normCdf(z);
    else p = 2 * (1 - normCdf(Math.abs(z)));
    var exactP = null;
    if (alternative === "greater") exactP = binomSfGE(x, n, p0);
    else if (alternative === "less") exactP = binomCdfLE(x, n, p0);
    else {
      var px = binomPmf(x, n, p0), tot = 0, k;
      for (k = 0; k <= n; k++) if (binomPmf(k, n, p0) <= px * (1 + 1e-9)) tot += binomPmf(k, n, p0);
      exactP = Math.min(1, tot);
    }
    var st = { x: x, n: n, phat: ph, p0: p0, z: z, p: p, exactP: exactP };
    return { title: "母比率の検定（1標本）", stat: st, display: [
      { caption: "検定結果（H0: p = " + p0 + "、成功 " + x + " / n=" + n + "）",
        headers: ["標本比率", "z統計量", "p値（正規近似）", "p値（正確二項）"], rows: [[ph, z, p, exactP]] } ],
      notes: ["z統計量の標準誤差は標本比率で計算します（statsmodels proportions_ztest と同じ方式。標本比率が0/1のときは p0 で計算）。正確二項検定の両側p値は scipy.stats.binomtest と同じ定義です。"] };
  }
  function proportionDiff(x, y, conf) {
    conf = conf || 0.95;
    var a = readBinary(x, "第1群"), b = readBinary(y, "第2群");
    var n1 = a.length, n2 = b.length, x1 = sum(a), x2 = sum(b);
    var p1 = x1 / n1, p2 = x2 / n2, diff = p1 - p2;
    var z = normPpf(1 - (1 - conf) / 2);
    var seCI = Math.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2);
    var ci = [diff - z * seCI, diff + z * seCI];
    var pp = (x1 + x2) / (n1 + n2);
    var seT = Math.sqrt(pp * (1 - pp) * (1 / n1 + 1 / n2));
    var zt = seT > 0 ? diff / seT : NaN;
    var pv = isFinite(zt) ? 2 * (1 - normCdf(Math.abs(zt))) : NaN;
    var st = { p1: p1, p2: p2, diff: diff, ciLower: ci[0], ciUpper: ci[1], z: zt, p: pv,
      n1: n1, n2: n2, x1: x1, x2: x2 };
    return { title: "母比率の差の推定・検定（2標本）", stat: st, display: [
      { caption: "標本比率（第1群 " + x1 + "/" + n1 + "、第2群 " + x2 + "/" + n2 + "）",
        headers: ["群", "標本比率"], rows: [["第1群", p1], ["第2群", p2], ["差（第1群−第2群）", diff]] },
      { caption: "差の " + Math.round(conf * 100) + "% 信頼区間（Wald）と検定（プールした z 検定）",
        headers: ["下限", "上限", "z統計量", "p値"], rows: [[ci[0], ci[1], zt, pv]] } ],
      notes: ["信頼区間は非プールの標準誤差、検定は帰無仮説のもとでプールした標準誤差を使います（statsmodels と同じ方式）。"] };
  }

  /* ================= v3-A5. ケンドールの順位相関行列 ================= */
  function kendallPair(x, y) {
    var n = x.length, conc = 0, disc = 0, i, j;
    var tieX = {}, tieY = {};
    x.forEach(function (v) { tieX[v] = (tieX[v] || 0) + 1; });
    y.forEach(function (v) { tieY[v] = (tieY[v] || 0) + 1; });
    for (i = 0; i < n; i++) for (j = i + 1; j < n; j++) {
      var sx = Math.sign(x[j] - x[i]), sy = Math.sign(y[j] - y[i]);
      if (sx === 0 || sy === 0) continue;
      if (sx === sy) conc++; else disc++;
    }
    function tieSum(obj) { var s = 0; for (var k in obj) { var t = obj[k]; if (t > 1) s += t * (t - 1) / 2; } return s; }
    var n0 = n * (n - 1) / 2, n1 = tieSum(tieX), n2 = tieSum(tieY);
    var tau = (conc - disc) / Math.sqrt((n0 - n1) * (n0 - n2));
    function tieV(obj) {
      var v0 = 0, v1 = 0, v2 = 0;
      for (var k in obj) { var t = obj[k]; if (t > 1) { v0 += t * (t - 1) * (2 * t + 5); v1 += t * (t - 1) * (t - 2); v2 += t * (t - 1); } }
      return [v0, v1, v2];
    }
    var tx = tieV(tieX), ty = tieV(tieY);
    var s = conc - disc;
    var varS = (n * (n - 1) * (2 * n + 5) - tx[0] - ty[0]) / 18
      + (tx[1] * ty[1]) / (9 * n * (n - 1) * (n - 2))
      + (tx[2] * ty[2]) / (2 * n * (n - 1));
    var z = varS > 0 ? s / Math.sqrt(varS) : NaN;
    var p = isFinite(z) ? 2 * (1 - normCdf(Math.abs(z))) : NaN;
    return { tau: tau, p: p, z: z };
  }
  function kendallMatrix(cols, labels) {
    var cs = pairedCols(cols), k = cs.length;
    if (k < 2) throw new Error("2列以上のデータが必要です");
    labels = labels || cs.map(function (_, i) { return "変数" + (i + 1); });
    var tauM = [], pM = [], i, j;
    for (i = 0; i < k; i++) {
      tauM.push([]); pM.push([]);
      for (j = 0; j < k; j++) {
        if (i === j) { tauM[i].push(1); pM[i].push(0); }
        else if (j < i) { tauM[i].push(tauM[j][i]); pM[i].push(pM[j][i]); }
        else { var r = kendallPair(cs[i], cs[j]); tauM[i].push(r.tau); pM[i].push(r.p); }
      }
    }
    var st = { tau: tauM, p: pM, n: cs[0].length };
    function block(cap, M) {
      return { caption: cap, headers: [""].concat(labels),
        rows: labels.map(function (lb, ii) { return [lb].concat(M[ii]); }) };
    }
    return { title: "ケンドールの順位相関行列（tau-b）", stat: st,
      display: [block("ケンドールの tau-b", tauM), block("p値（正規近似、タイ補正あり）", pM)],
      notes: ["p値はタイ補正つき正規近似です（scipy.stats.kendalltau の method='asymptotic' と同じ方式）。"] };
  }


  /* ================= v3-B 共通: カイ二乗計算 ================= */
  function chiSquareCalc(table) {
    var rows = table.length, cols = table[0].length, i, j;
    var rt = table.map(function (r) { return sum(r); });
    var ct = [], N = sum(rt);
    for (j = 0; j < cols; j++) { var s = 0; for (i = 0; i < rows; i++) s += table[i][j]; ct.push(s); }
    var stat = 0, expected = [];
    for (i = 0; i < rows; i++) {
      expected.push([]);
      for (j = 0; j < cols; j++) {
        var e = rt[i] * ct[j] / N;
        expected[i].push(e);
        if (e > 0) stat += Math.pow(table[i][j] - e, 2) / e;
      }
    }
    var df = (rows - 1) * (cols - 1);
    return { statistic: stat, df: df, p: chi2Sf(stat, df), expected: expected,
      rowTotals: rt, colTotals: ct, n: N };
  }

  /* ================= v3-B1. クラスカル=ウォリス検定 ================= */
  function kruskalWallis(groups, labels) {
    var gs = groups.map(cleanNums);
    if (gs.length < 2) throw new Error("2群以上のデータが必要です");
    labels = labels || gs.map(function (_, i) { return "群" + (i + 1); });
    var all = [], N = 0;
    gs.forEach(function (g, gi) { g.forEach(function (v) { all.push([v, gi]); N++; }); });
    var sorted = all.slice().sort(function (a, b) { return a[0] - b[0]; });
    var R = gs.map(function () { return 0; }), i = 0, tie = 0;
    while (i < N) {
      var j = i;
      while (j + 1 < N && sorted[j + 1][0] === sorted[i][0]) j++;
      var avg = (i + j) / 2 + 1, t = j - i + 1;
      if (t > 1) tie += t * t * t - t;
      for (var m = i; m <= j; m++) R[sorted[m][1]] += avg;
      i = j + 1;
    }
    var H = 0;
    gs.forEach(function (g, gi) { H += R[gi] * R[gi] / g.length; });
    H = 12 / (N * (N + 1)) * H - 3 * (N + 1);
    var corr = 1 - tie / (N * N * N - N);
    if (corr > 0) H /= corr;
    var df = gs.length - 1, p = chi2Sf(H, df);
    var st = { statistic: H, df: df, p: p, rankSums: R, n: gs.map(function (g) { return g.length; }) };
    return { title: "クラスカル=ウォリス検定", stat: st, display: [
      { caption: "群別順位和", headers: ["群", "件数", "順位和", "平均順位"],
        rows: labels.map(function (lb, gi) { return [lb, gs[gi].length, R[gi], R[gi] / gs[gi].length]; }) },
      { caption: "検定結果", headers: ["H統計量（タイ補正あり）", "自由度", "p値"], rows: [[H, df, p]] } ],
      notes: ["p値はカイ二乗分布による近似です（scipy.stats.kruskal と同じ方式）。"] };
  }

  /* ================= v3-B2. フリードマン検定 ================= */
  function friedmanTest(cols, labels) {
    var cs = pairedCols(cols), k = cs.length;
    if (k < 2) throw new Error("2列以上のデータが必要です");
    var b = cs[0].length;
    labels = labels || cs.map(function (_, i) { return "条件" + (i + 1); });
    var rankSums = cs.map(function () { return 0; }), r, j;
    for (r = 0; r < b; r++) {
      var rowVals = cs.map(function (c) { return c[r]; });
      var rr = ranks(rowVals);
      for (j = 0; j < k; j++) rankSums[j] += rr[j];
    }
    var ss = sum(rankSums.map(function (v) { return v * v; }));
    var stat = 12 / (b * k * (k + 1)) * ss - 3 * b * (k + 1);
    var df = k - 1, p = chi2Sf(stat, df);
    var st = { statistic: stat, df: df, p: p, rankSums: rankSums, blocks: b };
    return { title: "フリードマン検定", stat: st, display: [
      { caption: "条件別順位和（ブロック数 " + b + "）", headers: ["条件", "順位和", "平均順位"],
        rows: labels.map(function (lb, j2) { return [lb, rankSums[j2], rankSums[j2] / b]; }) },
      { caption: "検定結果", headers: ["カイ二乗統計量", "自由度", "p値"], rows: [[stat, df, p]] } ],
      notes: ["各ブロック内で順位付けし、タイは平均順位にします（scipy.stats.friedmanchisquare と同じ方式）。"] };
  }

  /* ================= v3-B3. コクランのQ検定 ================= */
  function cochranQ(cols) {
    var cs = pairedCols(cols), k = cs.length;
    if (k < 2) throw new Error("2列以上のデータが必要です");
    cs.forEach(function (c) { c.forEach(function (v) { if (v !== 0 && v !== 1) throw new Error("コクランのQ検定は 0/1 データ用です"); }); });
    var b = cs[0].length, T = cs.map(function (c) { return sum(c); }), i, j;
    var ls = 0, ls2 = 0;
    for (i = 0; i < b; i++) {
      var s = 0;
      for (j = 0; j < k; j++) s += cs[j][i];
      ls += s; ls2 += s * s;
    }
    var num = (k - 1) * (k * sum(T.map(function (v) { return v * v; })) - Math.pow(sum(T), 2));
    var den = k * ls - ls2;
    if (den === 0) throw new Error("Q統計量を計算できません（行和にばらつきがありません）");
    var Q = num / den, df = k - 1, p = chi2Sf(Q, df);
    var st = { statistic: Q, df: df, p: p, colSums: T, blocks: b };
    return { title: "コクランのQ検定", stat: st, display: [
      { caption: "条件別の成功数（ブロック数 " + b + "）", headers: ["条件", "成功数"],
        rows: T.map(function (v, j2) { return ["条件" + (j2 + 1), v]; }) },
      { caption: "検定結果", headers: ["Q統計量", "自由度", "p値"], rows: [[Q, df, p]] } ],
      notes: ["対応のある 0/1 データ（行=ブロック、列=条件）に対する検定です（statsmodels cochrans_q と同じ定義）。"] };
  }

  /* ================= v3-B4. ヨンクヒール=タプストラ検定 ================= */
  function jonckheereTerpstra(groups, labels) {
    var gs = groups.map(cleanNums), k = gs.length;
    if (k < 2) throw new Error("2群以上のデータが必要です");
    labels = labels || gs.map(function (_, i) { return "群" + (i + 1); });
    var J = 0, i, j, a, b;
    for (i = 0; i < k; i++) for (j = i + 1; j < k; j++) {
      for (a = 0; a < gs[i].length; a++) for (b = 0; b < gs[j].length; b++) {
        if (gs[j][b] > gs[i][a]) J += 1;
        else if (gs[j][b] === gs[i][a]) J += 0.5;
      }
    }
    var ns = gs.map(function (g) { return g.length; }), N = sum(ns);
    var meanJ = (N * N - sum(ns.map(function (v) { return v * v; }))) / 4;
    var all = [];
    gs.forEach(function (g) { g.forEach(function (v) { all.push(v); }); });
    var tieT = {};
    all.forEach(function (v) { tieT[v] = (tieT[v] || 0) + 1; });
    function tieTerm(fn) { var s = 0; for (var key in tieT) { if (tieT[key] > 1) s += fn(tieT[key]); } return s; }
    var S1 = tieTerm(function (t) { return t * (t - 1) * (2 * t + 5); });
    var varJ = (N * (N - 1) * (2 * N + 5) - sum(ns.map(function (v) { return v * (v - 1) * (2 * v + 5); })) - S1) / 72;
    var S2 = tieTerm(function (t) { return t * (t - 1) * (t - 2); });
    var S3 = tieTerm(function (t) { return t * (t - 1); });
    var g2 = sum(ns.map(function (v) { return v * (v - 1) * (v - 2); }));
    var g3 = sum(ns.map(function (v) { return v * (v - 1); }));
    varJ += (S2 * g2) / (36 * N * (N - 1) * (N - 2)) + (S3 * g3) / (8 * N * (N - 1));
    var z = (J - meanJ) / Math.sqrt(varJ);
    var p = 2 * (1 - normCdf(Math.abs(z)));
    var st = { statistic: J, expected: meanJ, variance: varJ, z: z, p: p };
    return { title: "ヨンクヒール=タプストラ検定", stat: st, display: [
      { caption: "検定結果（群の順序に沿った傾向、両側）",
        headers: ["J統計量", "帰無仮説での期待値", "分散", "z値", "p値（正規近似）"], rows: [[J, meanJ, varJ, z, p]] } ],
      notes: ["群は入力した列の順に水準が上がるものとして検定します。分散はタイ補正つき（Hollander & Wolfe の式）、p値は正規近似（連続性補正なし）です。"] };
  }

  /* ================= v3-B5. 中央値検定（Mood） ================= */
  function medianTest(groups, labels) {
    var gs = groups.map(cleanNums), k = gs.length;
    if (k < 2) throw new Error("2群以上のデータが必要です");
    labels = labels || gs.map(function (_, i) { return "群" + (i + 1); });
    var all = [];
    gs.forEach(function (g) { g.forEach(function (v) { all.push(v); }); });
    var med = quantile(sortedCopy(all), 0.5);
    var above = gs.map(function (g) { return g.filter(function (v) { return v > med; }).length; });
    var below = gs.map(function (g, i) { return g.length - above[i]; });
    var table = [above, below];
    var cs = chiSquareCalc(table);
    var st = { statistic: cs.statistic, df: cs.df, p: cs.p, grandMedian: med, table: table };
    return { title: "中央値検定（Mood）", stat: st, display: [
      { caption: "全体中央値 " + med + " による分割表", headers: ["群", "中央値より大", "中央値以下"],
        rows: labels.map(function (lb, i) { return [lb, above[i], below[i]]; }) },
      { caption: "検定結果（分割表のカイ二乗検定）", headers: ["カイ二乗統計量", "自由度", "p値"],
        rows: [[cs.statistic, cs.df, cs.p]] } ],
      notes: ["scipy.stats.median_test と同じ分割（中央値より大／以下）とカイ二乗検定です。"] };
  }

  /* ================= v3-B6. ブルンナー=ムンツェル検定 ================= */
  function brunnerMunzel(x, y, alternative) {
    alternative = alternative || "two-sided";
    var a = cleanNums(x), b = cleanNums(y), n1 = a.length, n2 = b.length;
    if (n1 < 2 || n2 < 2) throw new Error("各群2件以上のデータが必要です");
    var pooled = a.concat(b);
    var rankC = ranks(pooled), rankCx = rankC.slice(0, n1), rankCy = rankC.slice(n1);
    var rankX = ranks(a), rankY = ranks(b);
    var mCx = mean(rankCx), mCy = mean(rankCy), mX = mean(rankX), mY = mean(rankY);
    var Sx = sum(rankCx.map(function (v, i) { var d = v - rankX[i] - mCx + mX; return d * d; })) / (n1 - 1);
    var Sy = sum(rankCy.map(function (v, i) { var d = v - rankY[i] - mCy + mY; return d * d; })) / (n2 - 1);
    var W = n1 * n2 * (mCy - mCx) / ((n1 + n2) * Math.sqrt(n1 * Sx + n2 * Sy));
    var dfNum = Math.pow(n1 * Sx + n2 * Sy, 2);
    var dfDen = Math.pow(n1 * Sx, 2) / (n1 - 1) + Math.pow(n2 * Sy, 2) / (n2 - 1);
    var df = dfNum / dfDen, p;
    if (alternative === "greater") p = 1 - tCdf(W, df);
    else if (alternative === "less") p = tCdf(W, df);
    else p = 2 * (1 - tCdf(Math.abs(W), df));
    var phat = (mCy - mCx) / (n1 + n2) + 0.5;
    var st = { statistic: W, df: df, p: p, pEstimate: phat };
    return { title: "ブルンナー=ムンツェル検定", stat: st, display: [
      { caption: "検定結果（t分布によるp値）", headers: ["W統計量", "自由度", "p値", "P(X<Y)+0.5P(X=Y) の推定"], rows: [[W, df, p, phat]] } ],
      notes: ["等分散を仮定しない順位ベースの検定です（scipy.stats.brunnermunzel、distribution='t' と同じ方式）。"] };
  }

  /* ================= v3-B7. 2標本コルモゴロフ=スミルノフ検定 ================= */
  function kolmogorovSf(lam) {
    if (lam <= 0) return 1;
    var s = 0, k, term;
    for (k = 1; k <= 200; k++) {
      term = 2 * (k % 2 === 1 ? 1 : -1) * Math.exp(-2 * k * k * lam * lam);
      s += term;
      if (Math.abs(term) < 1e-12) break;
    }
    return Math.min(1, Math.max(0, s));
  }
  function ksTwoSample(x, y) {
    var a = sortedCopy(cleanNums(x)), b = sortedCopy(cleanNums(y));
    var n1 = a.length, n2 = b.length;
    if (n1 < 2 || n2 < 2) throw new Error("各群2件以上のデータが必要です");
    var vals = sortedCopy(a.concat(b)), D = 0;
    var ia = 0, ib = 0;
    vals.forEach(function (v) {
      while (ia < n1 && a[ia] <= v) ia++;
      while (ib < n2 && b[ib] <= v) ib++;
      D = Math.max(D, Math.abs(ia / n1 - ib / n2));
    });
    var en = Math.sqrt(n1 * n2 / (n1 + n2));
    var lam = (en + 0.12 + 0.11 / en) * D;
    var p = kolmogorovSf(lam);
    var st = { statistic: D, p: p };
    return { title: "2標本コルモゴロフ=スミルノフ検定", stat: st, display: [
      { caption: "検定結果（漸近法）", headers: ["D統計量", "p値"], rows: [[D, p]] } ],
      notes: ["p値は漸近近似です（scipy.stats.ks_2samp の method='asymp' と同じ式）。小標本では近似が粗くなります。"] };
  }

  /* ================= v3-B8. 残差分析 ================= */
  function residualAnalysis(table) {
    var tbl = table.map(function (r) { return r.map(Number); });
    var cs = chiSquareCalc(tbl);
    var rows = [], i, j;
    var adj = [], pv = [];
    for (i = 0; i < tbl.length; i++) {
      adj.push([]); pv.push([]);
      var row = ["行" + (i + 1)];
      for (j = 0; j < tbl[0].length; j++) {
        var rp = cs.rowTotals[i] / cs.n, cp = cs.colTotals[j] / cs.n;
        var denom = Math.sqrt(cs.expected[i][j] * (1 - rp) * (1 - cp));
        var r = denom > 0 ? (tbl[i][j] - cs.expected[i][j]) / denom : NaN;
        adj[i].push(r);
        pv[i].push(isFinite(r) ? 2 * (1 - normCdf(Math.abs(r))) : NaN);
        row.push(r);
      }
      rows.push(row);
    }
    var st = { adjustedResiduals: adj, pValues: pv, statistic: cs.statistic, df: cs.df, p: cs.p, expected: cs.expected };
    return { title: "残差分析（調整済み残差）", stat: st, display: [
      { caption: "独立性のカイ二乗検定", headers: ["カイ二乗統計量", "自由度", "p値"], rows: [[cs.statistic, cs.df, cs.p]] },
      { caption: "調整済み残差（|値| が約1.96を超えるセルが有意）",
        headers: [""].concat(tbl[0].map(function (_, j2) { return "列" + (j2 + 1); })), rows: rows },
      { caption: "各セルの p値（標準正規分布）",
        headers: [""].concat(tbl[0].map(function (_, j2) { return "列" + (j2 + 1); })),
        rows: pv.map(function (r, i2) { return ["行" + (i2 + 1)].concat(r); }) } ],
      notes: ["調整済み残差は (観測−期待)/√(期待×(1−行比率)×(1−列比率)) で、近似的に標準正規分布に従います。"] };
  }

  /* ================= v3-B9. リスク比・オッズ比 ================= */
  function riskOdds(t) {
    if (t.length !== 2 || t[0].length !== 2) throw new Error("2行2列の表にしてください");
    var a = t[0][0], b = t[0][1], c = t[1][0], d = t[1][1];
    if ([a, b, c, d].some(function (v) { return !(v > 0); })) throw new Error("セルに0がある場合は計算できません");
    var rr = (a / (a + b)) / (c / (c + d));
    var or_ = (a * d) / (b * c);
    var z = normPpf(0.975);
    var seRR = Math.sqrt(1 / a - 1 / (a + b) + 1 / c - 1 / (c + d));
    var seOR = Math.sqrt(1 / a + 1 / b + 1 / c + 1 / d);
    var rrCi = [Math.exp(Math.log(rr) - z * seRR), Math.exp(Math.log(rr) + z * seRR)];
    var orCi = [Math.exp(Math.log(or_) - z * seOR), Math.exp(Math.log(or_) + z * seOR)];
    var st = { riskRatio: rr, rrLower: rrCi[0], rrUpper: rrCi[1],
      oddsRatio: or_, orLower: orCi[0], orUpper: orCi[1],
      risk1: a / (a + b), risk2: c / (c + d) };
    return { title: "リスク比・オッズ比（2×2表）", stat: st, display: [
      { caption: "表（行=群、列=[イベントあり, なし]）", headers: ["群", "リスク", "イベント", "非イベント"],
        rows: [["第1行（群1）", st.risk1, a, b], ["第2行（群2）", st.risk2, c, d]] },
      { caption: "効果量と95%信頼区間（対数法）", headers: ["指標", "推定値", "95%CI下限", "95%CI上限"], rows: [
        ["リスク比", rr, rrCi[0], rrCi[1]],
        ["オッズ比", or_, orCi[0], orCi[1]] ] } ],
      notes: ["リスク比・オッズ比とも第1行を第2行で割った値です。信頼区間は statsmodels Table2x2 と同じ対数法です。"] };
  }

  /* ================= v3-B10. コクラン=アーミテージ傾向検定 ================= */
  function cochranArmitage(table, scores) {
    if (table.length !== 2) throw new Error("2行（成功/失敗）×列（順序カテゴリ）の表にしてください");
    var k = table[0].length;
    scores = scores || table[0].map(function (_, i) { return i + 1; });
    var x = table[0], n = table[0].map(function (v, i) { return v + table[1][i]; });
    var N = sum(n), X = sum(x), pbar = X / N;
    var tbar = sum(n.map(function (v, i) { return v * scores[i]; })) / N;
    var num = sum(n.map(function (v, i) { return (x[i] / v - pbar) * v * (scores[i] - tbar); }));
    var den = Math.sqrt(pbar * (1 - pbar) * sum(n.map(function (v, i) { return v * Math.pow(scores[i] - tbar, 2); })));
    var z = num / den, p = 2 * (1 - normCdf(Math.abs(z)));
    var st = { z: z, p: p, scores: scores };
    return { title: "コクラン=アーミテージ傾向検定", stat: st, display: [
      { caption: "カテゴリ別成功率", headers: ["カテゴリ", "スコア", "成功", "件数", "成功率"],
        rows: x.map(function (v, i) { return ["カテゴリ" + (i + 1), scores[i], v, n[i], v / n[i]]; }) },
      { caption: "検定結果（両側）", headers: ["z統計量", "p値"], rows: [[z, p]] } ],
      notes: ["スコアは列の順に 1,2,3,… を使います。成功率の単調な傾向を検定します。"] };
  }

  /* ================= v3-B11. マンテル=ヘンツェル検定 ================= */
  function mantelHaenszel(tables) {
    if (!tables.length) throw new Error("層別の2×2表が必要です");
    var num = 0, den = 0, cmhNum = 0, cmhDen = 0, rows = [];
    tables.forEach(function (t, si) {
      var a = t[0][0], b = t[0][1], c = t[1][0], d = t[1][1];
      var n = a + b + c + d;
      num += a * d / n; den += b * c / n;
      var e = (a + b) * (a + c) / n;
      var v = (a + b) * (c + d) * (a + c) * (b + d) / (n * n * (n - 1));
      cmhNum += a - e; cmhDen += v;
      rows.push(["層" + (si + 1), a, b, c, d, (a * d) / (b * c)]);
    });
    var orMH = num / den;
    var stat = cmhNum * cmhNum / cmhDen;
    var p = chi2Sf(stat, 1);
    var st = { oddsRatioMH: orMH, statistic: stat, p: p };
    return { title: "マンテル=ヘンツェル検定", stat: st, display: [
      { caption: "層別2×2表", headers: ["層", "a", "b", "c", "d", "層別オッズ比"], rows: rows },
      { caption: "共通オッズ比と CMH 検定（H0: 共通オッズ比=1）",
        headers: ["MH共通オッズ比", "CMH統計量", "p値"], rows: [[orMH, stat, p]] } ],
      notes: ["入力は 2×2 表を縦に並べた形式（2行ごとに1層）です。CMH統計量は連続性補正なしです（statsmodels StratifiedTable と同じ定義）。"] };
  }

  /* ================= v3-B12. マクネマー検定 ================= */
  function mcnemarTest(t) {
    if (t.length !== 2 || t[0].length !== 2) throw new Error("2行2列の表にしてください");
    var b = t[0][1], c = t[1][0], n = b + c;
    var statCorr = n > 0 ? Math.pow(Math.abs(b - c) - 1, 2) / n : 0;
    var pCorr = chi2Sf(statCorr, 1);
    var statNo = n > 0 ? Math.pow(b - c, 2) / n : 0;
    var pNo = chi2Sf(statNo, 1);
    var kMin = Math.min(b, c);
    var exactP = Math.min(1, 2 * binomCdfLE(kMin, n, 0.5));
    var st = { statistic: statCorr, p: pCorr, statisticNoCorr: statNo, pNoCorr: pNo,
      exactP: exactP, b: b, c: c };
    return { title: "マクネマー検定", stat: st, display: [
      { caption: "検定結果（不一致ペア b=" + b + ", c=" + c + "）",
        headers: ["方法", "統計量", "p値"], rows: [
          ["カイ二乗（連続性補正あり）", statCorr, pCorr],
          ["カイ二乗（補正なし）", statNo, pNo],
          ["正確二項検定", "", exactP] ] } ],
      notes: ["対応のある2値データの 2×2 表に対する検定です（statsmodels mcnemar と同じ定義）。"] };
  }

  /* ================= v3-B13. カッパ係数 ================= */
  function cohenKappa(table) {
    var k = table.length, i, j;
    if (k < 2 || table.some(function (r) { return r.length !== k; })) throw new Error("正方の度数表にしてください");
    var N = 0, po = 0;
    var rt = table.map(function (r) { return sum(r); });
    var ct = [];
    for (j = 0; j < k; j++) { var s = 0; for (i = 0; i < k; i++) s += table[i][j]; ct.push(s); }
    table.forEach(function (r) { r.forEach(function (v) { N += v; }); });
    for (i = 0; i < k; i++) po += table[i][i];
    po /= N;
    var pe = 0;
    for (i = 0; i < k; i++) pe += rt[i] * ct[i];
    pe /= N * N;
    var kappa = (po - pe) / (1 - pe);
    var st = { kappa: kappa, po: po, pe: pe, n: N };
    return { title: "カッパ係数（Cohen、重みなし）", stat: st, display: [
      { caption: "一致率とカッパ係数", headers: ["観測一致率 Po", "偶然一致率 Pe", "カッパ係数 κ"], rows: [[po, pe, kappa]] } ],
      notes: ["2名の評価者の一致度です。κ の解釈の目安: 0.61〜0.80 で十分な一致、0.81以上でほぼ完全な一致（Landis & Koch）。"] };
  }


  /* ================= v3-C 共通: BFGS 最適化と数値ヘッセ行列 ================= */
  function bfgsMinimize(fn, grad, x0, maxIter) {
    var n = x0.length, x = x0.slice(), f = fn(x), g = grad(x), i, j;
    var H = [];
    for (i = 0; i < n; i++) { H.push([]); for (j = 0; j < n; j++) H[i].push(i === j ? 1 : 0); }
    for (var iter = 0; iter < (maxIter || 500); iter++) {
      var dir = H.map(function (row) { return -sum(row.map(function (v, jj) { return v * g[jj]; })); });
      var gnorm = Math.sqrt(sum(g.map(function (v) { return v * v; })));
      if (gnorm < 1e-9) break;
      var gd = sum(g.map(function (v, ii) { return v * dir[ii]; }));
      var alpha = 1, fNew = Infinity, xNew = null, ok = false;
      for (var ls = 0; ls < 40; ls++) {
        xNew = x.map(function (v, ii) { return v + alpha * dir[ii]; });
        fNew = fn(xNew);
        if (isFinite(fNew) && fNew <= f + 1e-4 * alpha * gd) { ok = true; break; }
        alpha *= 0.5;
      }
      if (!ok) break;
      var gNew = grad(xNew);
      var s = xNew.map(function (v, ii) { return v - x[ii]; });
      var yv = gNew.map(function (v, ii) { return v - g[ii]; });
      var ys = sum(s.map(function (v, ii) { return v * yv[ii]; }));
      if (ys > 1e-14) {
        var rho = 1 / ys;
        var Hy = H.map(function (row) { return sum(row.map(function (v, jj) { return v * yv[jj]; })); });
        var yH = [];
        for (j = 0; j < n; j++) { var acc = 0; for (i = 0; i < n; i++) acc += yv[i] * H[i][j]; yH.push(acc); }
        var yHy = sum(yv.map(function (v, ii) { return v * Hy[ii]; }));
        for (i = 0; i < n; i++) for (j = 0; j < n; j++) {
          H[i][j] += -rho * (s[i] * yH[j] + Hy[i] * s[j]) + (rho + rho * rho * yHy) * s[i] * s[j];
        }
      }
      x = xNew; f = fNew; g = gNew;
    }
    return { x: x, f: f, g: g, H: H };
  }
  function numericHessian(grad, x) {
    var n = x.length, H = [], i, j;
    for (i = 0; i < n; i++) H.push(new Array(n).fill(0));
    for (i = 0; i < n; i++) {
      var h = 1e-5 * Math.max(1, Math.abs(x[i]));
      var xp = x.slice(), xm = x.slice();
      xp[i] += h; xm[i] -= h;
      var gp = grad(xp), gm = grad(xm);
      for (j = 0; j < n; j++) H[j][i] = (gp[j] - gm[j]) / (2 * h);
    }
    for (i = 0; i < n; i++) for (j = i + 1; j < n; j++) { var v = (H[i][j] + H[j][i]) / 2; H[i][j] = v; H[j][i] = v; }
    return H;
  }

  /* ================= v3-C1. 因子分析（主因子法＋バリマックス回転） ================= */
  function varimaxRotate(Lin, gamma, maxIter, tol) {
    gamma = gamma === undefined ? 1 : gamma;
    // Kaiser 正規化（行を共通性の平方根で割ってから回転し、後で戻す。factor_analyzer と同じ方式）
    var rowNorm = Lin.map(function (row) { return Math.sqrt(sum(row.map(function (v) { return v * v; }))); });
    var L = Lin.map(function (row, ii) {
      return row.map(function (v) { return rowNorm[ii] > 1e-12 ? v / rowNorm[ii] : 0; });
    });
    var p = L.length, m = L[0].length, i, j;
    var R = [];
    for (i = 0; i < m; i++) { R.push([]); for (j = 0; j < m; j++) R[i].push(i === j ? 1 : 0); }
    var dOld = 0;
    for (var iter = 0; iter < (maxIter || 100); iter++) {
      var Lambda = matMul(L, R);
      var LtL = matMul(transpose(Lambda), Lambda);
      var M = Lambda.map(function (row) {
        return row.map(function (v, jj) {
          return Math.pow(v, 3) - (gamma / p) * v * LtL[jj][jj];
        });
      });
      var G = matMul(transpose(L), M);
      var GtG = matMul(transpose(G), G);
      var eig = jacobiEigen(GtG);
      var S = eig.values.map(function (v) { return Math.sqrt(Math.max(v, 0)); });
      var V = [];
      for (i = 0; i < m; i++) { V.push([]); for (j = 0; j < m; j++) V[i].push(eig.vectors[j][i]); }
      var U = matMul(G, V).map(function (row) {
        return row.map(function (v, jj) { return S[jj] > 1e-12 ? v / S[jj] : 0; });
      });
      R = matMul(U, transpose(V));
      var d = sum(S);
      if (dOld !== 0 && Math.abs(d - dOld) / dOld < (tol || 1e-6)) break;
      dOld = d;
    }
    var rotated = matMul(L, R);
    return rotated.map(function (row, ii) {
      return row.map(function (v) { return v * rowNorm[ii]; });
    });
  }
  function factorAnalysis(cols, labels, opts) {
    opts = opts || {};
    var m = opts.nFactors || 2;
    var cs = pairedCols(cols), k = cs.length;
    if (k < 3) throw new Error("3列以上のデータが必要です");
    if (m < 1 || m >= k) throw new Error("因子数は1〜変数の数−1にしてください");
    var n = cs[0].length;
    labels = labels || cs.map(function (_, i) { return "変数" + (i + 1); });
    var corrRes = correlationMatrix(cs, labels);
    var R = corrRes.stat.r;
    // 主成分法: 相関行列の固有値分解から負荷量 = 固有ベクトル × √固有値
    var eigR = jacobiEigen(R);
    var loadings = [];
    var i2, j2;
    for (i2 = 0; i2 < k; i2++) {
      loadings.push([]);
      for (j2 = 0; j2 < m; j2++) {
        loadings[i2].push(eigR.vectors[j2][i2] * Math.sqrt(Math.max(eigR.values[j2], 0)));
      }
    }
    var h2 = loadings.map(function (row) { return sum(row.map(function (v) { return v * v; })); });
    var rotated = varimaxRotate(loadings, 1, 1000, 1e-5);
    var ss = [];
    for (var j3 = 0; j3 < m; j3++) ss.push(sum(rotated.map(function (row) { return row[j3] * row[j3]; })));
    var order = ss.map(function (_, i3) { return i3; }).sort(function (a, b) { return ss[b] - ss[a]; });
    var rot2 = rotated.map(function (row) {
      return order.map(function (oi) {
        var col = rotated.map(function (r) { return r[oi]; });
        var mi = 0;
        col.forEach(function (v, ii) { if (Math.abs(v) > Math.abs(col[mi])) mi = ii; });
        var sign = col[mi] < 0 ? -1 : 1;
        return row[oi] * sign;
      });
    });
    var ssSorted = order.map(function (oi) { return ss[oi]; });
    var propVar = ssSorted.map(function (v) { return v / k; });
    var cumVar = [], acc = 0;
    propVar.forEach(function (v) { acc += v; cumVar.push(acc); });
    var st = { loadings: rot2, communalities: h2, ssLoadings: ssSorted,
      propVar: propVar, cumVar: cumVar, nFactors: m, n: n };
    return { title: "因子分析（主成分法・バリマックス回転）", stat: st, display: [
      { caption: "回転後の因子負荷量（因子数 " + m + "、n=" + n + "）",
        headers: ["変数"].concat(rot2[0].map(function (_, jj) { return "因子" + (jj + 1); })).concat(["共通性"]),
        rows: labels.map(function (lb, i4) { return [lb].concat(rot2[i4]).concat([h2[i4]]); }) },
      { caption: "因子ごとの寄与", headers: ["因子", "負荷平方和", "寄与率", "累積寄与率"],
        rows: ssSorted.map(function (v, jj) { return ["因子" + (jj + 1), v, propVar[jj], cumVar[jj]]; }) } ],
      notes: ["抽出は主成分法（相関行列の固有値分解、負荷量 = 固有ベクトル×√固有値）、回転は Kaiser 正規化つきバリマックス回転（γ=1）です（factor_analyzer の method='principal', rotation='varimax' と同じ定義）。因子の順序は回転後の負荷平方和の降順、符号は最大絶対値要素が正になる規約です。"] };
  }

  /* ================= v3-C2. 線形判別分析 ================= */
  function ldaAnalysis(yClass, xCols, labels) {
    var yy = cleanNums(yClass), n = yy.length;
    var cols = xCols.map(cleanNums);
    cols.forEach(function (c) { if (c.length !== n) throw new Error("件数が一致しません"); });
    var p = cols.length;
    labels = labels || cols.map(function (_, i) { return "x" + (i + 1); });
    var classes = [];
    yy.forEach(function (v) { if (classes.indexOf(v) < 0) classes.push(v); });
    classes.sort(function (a, b) { return a - b; });
    var G = classes.length;
    if (G < 2) throw new Error("クラスが2つ以上必要です");
    var means = classes.map(function (cv) {
      var idxs = [];
      yy.forEach(function (v, i) { if (v === cv) idxs.push(i); });
      return cols.map(function (c) { return mean(idxs.map(function (i) { return c[i]; })); });
    });
    var ns = classes.map(function (cv) { return yy.filter(function (v) { return v === cv; }).length; });
    var grand = cols.map(function (c) { return mean(c); });
    var Sw = [], Sb = [], i, j, a, b2;
    for (i = 0; i < p; i++) { Sw.push(new Array(p).fill(0)); Sb.push(new Array(p).fill(0)); }
    for (i = 0; i < n; i++) {
      var gi = classes.indexOf(yy[i]);
      for (a = 0; a < p; a++) for (b2 = 0; b2 < p; b2++) {
        Sw[a][b2] += (cols[a][i] - means[gi][a]) * (cols[b2][i] - means[gi][b2]);
      }
    }
    for (var g = 0; g < G; g++) {
      for (a = 0; a < p; a++) for (b2 = 0; b2 < p; b2++) {
        Sb[a][b2] += ns[g] * (means[g][a] - grand[a]) * (means[g][b2] - grand[b2]);
      }
    }
    var eigSw = jacobiEigen(Sw);
    if (eigSw.values.some(function (v) { return v <= 1e-12; })) throw new Error("群内分散行列が特異です");
    var SwInvHalf = [];
    for (i = 0; i < p; i++) SwInvHalf.push(new Array(p).fill(0));
    for (var q = 0; q < p; q++) {
      var vq = eigSw.vectors[q], lam = eigSw.values[q];
      for (a = 0; a < p; a++) for (b2 = 0; b2 < p; b2++) {
        SwInvHalf[a][b2] += vq[a] * vq[b2] / Math.sqrt(lam);
      }
    }
    var M = matMul(matMul(SwInvHalf, Sb), SwInvHalf);
    M = M.map(function (row, aa) { return row.map(function (v, bb) { return (v + M[bb][aa]) / 2; }); });
    var eig = jacobiEigen(M);
    var nDisc = Math.min(G - 1, p);
    var discCoefs = [];
    for (var d = 0; d < nDisc; d++) {
      var w = SwInvHalf.map(function (row) {
        return sum(row.map(function (v, jj) { return v * eig.vectors[d][jj]; }));
      });
      var mi = 0;
      w.forEach(function (v, ii) { if (Math.abs(v) > Math.abs(w[mi])) mi = ii; });
      if (w[mi] < 0) w = w.map(function (v) { return -v; });
      discCoefs.push(w);
    }
    var SwInvScatter = [];
    for (i = 0; i < p; i++) {
      SwInvScatter.push([]);
      for (j = 0; j < p; j++) {
        var sAcc = 0;
        for (var qq = 0; qq < p; qq++) sAcc += SwInvHalf[i][qq] * SwInvHalf[qq][j];
        SwInvScatter[i].push(sAcc);
      }
    }
    var linCoefs = classes.map(function (_, gi2) {
      return SwInvScatter.map(function (row) {
        return (n - G) * sum(row.map(function (v, jj) { return v * means[gi2][jj]; }));
      });
    });
    var linConst = classes.map(function (_, gi2) {
      var quad = 0;
      for (a = 0; a < p; a++) quad += means[gi2][a] * linCoefs[gi2][a];
      return -0.5 * quad + Math.log(ns[gi2] / n);
    });
    var pred = [], correct = 0, scores = [];
    for (i = 0; i < n; i++) {
      var xi = cols.map(function (c) { return c[i]; });
      var best = -Infinity, bg = 0;
      classes.forEach(function (_, gi2) {
        var val = sum(xi.map(function (v, jj) { return v * linCoefs[gi2][jj]; })) + linConst[gi2];
        if (val > best) { best = val; bg = gi2; }
      });
      pred.push(classes[bg]);
      if (classes[bg] === yy[i]) correct++;
      scores.push(discCoefs.map(function (w) {
        return sum(xi.map(function (v, jj) { return v * w[jj]; }));
      }));
    }
    var accuracy = correct / n;
    var confusion = classes.map(function (cv) {
      return classes.map(function (pv) {
        var cnt = 0;
        for (var ii = 0; ii < n; ii++) if (yy[ii] === cv && pred[ii] === pv) cnt++;
        return cnt;
      });
    });
    var st = { classes: classes, classMeans: means, eigenvalues: eig.values.slice(0, nDisc),
      discriminantCoefs: discCoefs, linearCoefs: linCoefs, linearConst: linConst,
      predicted: pred, accuracy: accuracy, confusion: confusion, scores: scores,
      priors: ns.map(function (v) { return v / n; }) };
    return { title: "線形判別分析", stat: st, display: [
      { caption: "クラス別平均", headers: ["クラス"].concat(labels),
        rows: classes.map(function (cv, gi2) { return ["クラス " + cv].concat(means[gi2]); }) },
      { caption: "判別関数の係数", headers: ["変数"].concat(discCoefs.map(function (_, dd) { return "判別関数" + (dd + 1); })),
        rows: labels.map(function (lb, jj) { return [lb].concat(discCoefs.map(function (w) { return w[jj]; })); }) },
      { caption: "分類結果（正判別率 " + accuracy.toPrecision(4) + "）",
        headers: ["実績 ＼ 予測"].concat(classes.map(function (cv) { return "クラス " + cv; })),
        rows: classes.map(function (cv, gi2) { return ["クラス " + cv].concat(confusion[gi2]); }) } ],
      notes: ["分類はプールした群内共分散を使う線形判別関数（事前確率は標本比率）によります。判別関数の係数は sklearn LinearDiscriminantAnalysis の scalings に対応します（符号規約を統一）。"] };
  }

  /* ================= v3-C3. 多項ロジスティック回帰 ================= */
  function multinomialLogit(y, xCols, labels) {
    var yy = cleanNums(y), n = yy.length;
    var cols = xCols.map(cleanNums);
    cols.forEach(function (c) { if (c.length !== n) throw new Error("件数が一致しません"); });
    var classes = [];
    yy.forEach(function (v) { if (classes.indexOf(v) < 0) classes.push(v); });
    classes.sort(function (a, b) { return a - b; });
    var K = classes.length;
    if (K < 3) throw new Error("カテゴリが3つ以上必要です（2つは二項ロジスティック回帰を使ってください）");
    var p = cols.length + 1, q = (K - 1) * p;
    labels = labels || cols.map(function (_, i) { return "x" + (i + 1); });
    var X = [], yi = [];
    for (var i = 0; i < n; i++) {
      var row = [1];
      for (var j = 0; j < cols.length; j++) row.push(cols[j][i]);
      X.push(row);
      yi.push(classes.indexOf(yy[i]));
    }
    function unpack(theta) {
      var B = [];
      for (var c = 0; c < K - 1; c++) B.push(theta.slice(c * p, (c + 1) * p));
      return B;
    }
    function nll(theta) {
      var B = unpack(theta), ll = 0;
      for (var ii = 0; ii < n; ii++) {
        var etas = [0], mx = 0;
        for (var c = 0; c < K - 1; c++) {
          var e = sum(X[ii].map(function (v, jj) { return v * B[c][jj]; }));
          etas.push(e);
          if (e > mx) mx = e;
        }
        var denom = 0;
        etas.forEach(function (e) { denom += Math.exp(e - mx); });
        ll += (yi[ii] === 0 ? 0 : etas[yi[ii]]) - mx - Math.log(denom);
      }
      return -ll;
    }
    function grad(theta) {
      var B = unpack(theta), g = new Array(q).fill(0);
      for (var ii = 0; ii < n; ii++) {
        var etas = [0], mx = 0, c, e;
        for (c = 0; c < K - 1; c++) {
          e = sum(X[ii].map(function (v, jj) { return v * B[c][jj]; }));
          etas.push(e); if (e > mx) mx = e;
        }
        var denom = 0;
        etas.forEach(function (ev) { denom += Math.exp(ev - mx); });
        for (c = 0; c < K - 1; c++) {
          var prob = Math.exp(etas[c + 1] - mx) / denom;
          var resid = (yi[ii] === c + 1 ? 1 : 0) - prob;
          for (var jj = 0; jj < p; jj++) g[c * p + jj] -= resid * X[ii][jj];
        }
      }
      return g;
    }
    var opt = bfgsMinimize(nll, grad, new Array(q).fill(0), 1000);
    var theta = opt.x;
    var H = numericHessian(grad, theta);
    var cov = matInverse(H);
    if (!cov) throw new Error("標準誤差を計算できませんでした");
    var se = cov.map(function (row, ii) { return Math.sqrt(Math.max(row[ii], 0)); });
    var B = unpack(theta);
    var ll = -opt.f;
    var counts = classes.map(function (cv) { return yy.filter(function (v) { return v === cv; }).length; });
    var llNull = sum(counts.map(function (cv) { return cv * Math.log(cv / n); }));
    var pseudoR2 = 1 - ll / llNull;
    var aic = 2 * q - 2 * ll;
    var names = ["切片"].concat(labels);
    var dispRows = [];
    for (var c2 = 0; c2 < K - 1; c2++) {
      names.forEach(function (nm, jj) {
        var idx = c2 * p + jj;
        var zv = theta[idx] / se[idx];
        dispRows.push(["カテゴリ " + classes[c2 + 1] + " vs " + classes[0], nm, theta[idx], se[idx], zv,
          2 * (1 - normCdf(Math.abs(zv)))]);
      });
    }
    var st = { coefficients: B, se: B.map(function (_, cc) { return se.slice(cc * p, (cc + 1) * p); }),
      logLik: ll, logLikNull: llNull, pseudoR2: pseudoR2, aic: aic, classes: classes, n: n };
    return { title: "多項ロジスティック回帰", stat: st, display: [
      { caption: "係数（基準カテゴリ: " + classes[0] + "）",
        headers: ["対比", "変数", "係数", "標準誤差", "z値", "p値"], rows: dispRows },
      { caption: "モデルの要約", headers: ["項目", "値"], rows: [
        ["対数尤度", ll], ["null対数尤度", llNull], ["McFadden 疑似R²", pseudoR2], ["AIC", aic], ["観測数", n] ] } ],
      notes: ["基準カテゴリは最小のカテゴリ値です。最適化は BFGS、標準誤差は数値ヘッセ行列の逆行列から計算しています（statsmodels MNLogit と照合）。"] };
  }

  /* ================= v3-C4. 順序ロジスティック回帰 ================= */
  function orderedLogit(y, xCols, labels) {
    var yy = cleanNums(y), n = yy.length;
    var cols = xCols.map(cleanNums);
    cols.forEach(function (c) { if (c.length !== n) throw new Error("件数が一致しません"); });
    var classes = [];
    yy.forEach(function (v) { if (classes.indexOf(v) < 0) classes.push(v); });
    classes.sort(function (a, b) { return a - b; });
    var K = classes.length;
    if (K < 3) throw new Error("順序カテゴリが3つ以上必要です");
    var kx = cols.length, ncut = K - 1;
    labels = labels || cols.map(function (_, i) { return "x" + (i + 1); });
    var yi = yy.map(function (v) { return classes.indexOf(v); });
    var X = [];
    for (var i = 0; i < n; i++) {
      var row = [];
      for (var j = 0; j < kx; j++) row.push(cols[j][i]);
      X.push(row);
    }
    function cutsOf(theta) {
      var cuts = [theta[kx]];
      for (var m = 1; m < ncut; m++) cuts.push(cuts[m - 1] + Math.exp(theta[kx + m]));
      return cuts;
    }
    function sig(z) { return 1 / (1 + Math.exp(-z)); }
    function dens(z) { var s = sig(z); return s * (1 - s); }
    function nll(theta) {
      var beta = theta.slice(0, kx), cuts = cutsOf(theta), ll = 0;
      for (var ii = 0; ii < n; ii++) {
        var eta = sum(X[ii].map(function (v, jj) { return v * beta[jj]; }));
        var q = yi[ii];
        var Fu = q < ncut ? sig(cuts[q] - eta) : 1;
        var Fl = q > 0 ? sig(cuts[q - 1] - eta) : 0;
        ll += Math.log(Math.max(Fu - Fl, 1e-300));
      }
      return -ll;
    }
    function grad(theta) {
      var beta = theta.slice(0, kx), cuts = cutsOf(theta);
      var g = new Array(theta.length).fill(0);
      var gCut = new Array(ncut).fill(0);
      for (var ii = 0; ii < n; ii++) {
        var eta = sum(X[ii].map(function (v, jj) { return v * beta[jj]; }));
        var q = yi[ii];
        var fu = q < ncut ? dens(cuts[q] - eta) : 0;
        var fl = q > 0 ? dens(cuts[q - 1] - eta) : 0;
        var Fu = q < ncut ? sig(cuts[q] - eta) : 1;
        var Fl = q > 0 ? sig(cuts[q - 1] - eta) : 0;
        var P = Math.max(Fu - Fl, 1e-300);
        var deta = (fl - fu) / P;
        for (var jj = 0; jj < kx; jj++) g[jj] -= deta * X[ii][jj];
        if (q < ncut) gCut[q] -= fu / P;
        if (q > 0) gCut[q - 1] += fl / P;
      }
      var suffix = 0, suffixArr = new Array(ncut).fill(0);
      for (var m = ncut - 1; m >= 0; m--) { suffix += gCut[m]; suffixArr[m] = suffix; }
      g[kx] = suffixArr[0];
      for (var m2 = 1; m2 < ncut; m2++) g[kx + m2] = suffixArr[m2] * Math.exp(theta[kx + m2]);
      return g;
    }
    var theta0 = new Array(kx).fill(0);
    var cum = 0, prevCut = 0;
    for (var m3 = 0; m3 < ncut; m3++) {
      cum += yy.filter(function (v) { return v === classes[m3]; }).length / n;
      var lg = Math.log(cum / (1 - cum));
      if (m3 === 0) { theta0.push(lg); prevCut = lg; }
      else theta0.push(Math.log(Math.max(lg - prevCut, 0.2)));
      if (m3 > 0) prevCut = lg;
    }
    var opt = bfgsMinimize(nll, grad, theta0, 1000);
    var theta = opt.x;
    var H = numericHessian(grad, theta);
    var cov = matInverse(H);
    if (!cov) throw new Error("標準誤差を計算できませんでした");
    var se = cov.map(function (row, ii) { return Math.sqrt(Math.max(row[ii], 0)); });
    var beta = theta.slice(0, kx), cuts = cutsOf(theta);
    var ll = -opt.f;
    var counts = classes.map(function (cv) { return yy.filter(function (v) { return v === cv; }).length; });
    var llNull = sum(counts.map(function (cv) { return cv * Math.log(cv / n); }));
    var pseudoR2 = 1 - ll / llNull;
    var aic = 2 * theta.length - 2 * ll;
    var rows = labels.map(function (lb, jj) {
      var zv = beta[jj] / se[jj];
      return [lb, beta[jj], se[jj], zv, 2 * (1 - normCdf(Math.abs(zv)))];
    });
    var cutRows = cuts.map(function (cv, m4) {
      var tp = theta[kx + m4];
      var zv = tp / se[kx + m4];
      return ["閾値 " + classes[m4] + "/" + classes[m4 + 1], cv, tp, se[kx + m4], zv,
        2 * (1 - normCdf(Math.abs(zv)))];
    });
    var st = { coefficients: beta, se: se.slice(0, kx), thresholds: cuts,
      thresholdParams: theta.slice(kx), thresholdSe: se.slice(kx),
      logLik: ll, logLikNull: llNull, pseudoR2: pseudoR2, aic: aic, classes: classes, n: n };
    return { title: "順序ロジスティック回帰", stat: st, display: [
      { caption: "係数", headers: ["変数", "係数", "標準誤差", "z値", "p値"], rows: rows },
      { caption: "閾値（カットポイント）", headers: ["閾値", "推定値", "変換パラメータ", "標準誤差", "z値", "p値"], rows: cutRows },
      { caption: "モデルの要約", headers: ["項目", "値"], rows: [
        ["対数尤度", ll], ["null対数尤度", llNull], ["McFadden 疑似R²", pseudoR2], ["AIC", aic], ["観測数", n] ] } ],
      notes: ["比例オッズモデルです。閾値は「最初の閾値＋差分の対数」でパラメータ化しています（statsmodels OrderedModel と同じ方式）。"] };
  }

  /* ================= v3-C5. 正準相関分析 ================= */
  function canonicalCorrelation(cols, labels, xCount) {
    var cs = pairedCols(cols), k = cs.length;
    var px = xCount || Math.floor(k / 2);
    if (px < 1 || px >= k) throw new Error("X変数の個数は1〜" + (k - 1) + " にしてください");
    var py = k - px, n = cs[0].length;
    labels = labels || cs.map(function (_, i) { return "変数" + (i + 1); });
    var corrRes = correlationMatrix(cs, labels);
    var R = corrRes.stat.r;
    function subMat(rowsIdx, colsIdx) {
      return rowsIdx.map(function (ri) { return colsIdx.map(function (ci) { return R[ri][ci]; }); });
    }
    var ix = [], iy = [], i;
    for (i = 0; i < px; i++) ix.push(i);
    for (i = 0; i < py; i++) iy.push(px + i);
    var Rxx = subMat(ix, ix), Ryy = subMat(iy, iy), Rxy = subMat(ix, iy);
    function invHalf(M) {
      var eig = jacobiEigen(M);
      if (eig.values.some(function (v) { return v <= 1e-12; })) throw new Error("相関行列が特異です");
      var out = [], a, b;
      for (a = 0; a < M.length; a++) out.push(new Array(M.length).fill(0));
      for (var q = 0; q < M.length; q++) {
        var vq = eig.vectors[q], lam = eig.values[q];
        for (a = 0; a < M.length; a++) for (b = 0; b < M.length; b++) out[a][b] += vq[a] * vq[b] / Math.sqrt(lam);
      }
      return out;
    }
    var RxxIH = invHalf(Rxx), RyyIH = invHalf(Ryy);
    var RyyInv0 = matInverse(Ryy);
    if (!RyyInv0) throw new Error("相関行列が特異です");
    var Mx = matMul(matMul(matMul(matMul(RxxIH, Rxy), RyyInv0), transpose(Rxy)), RxxIH);
    Mx = Mx.map(function (row, a) { return row.map(function (v, b) { return (v + Mx[b][a]) / 2; }); });
    var eig = jacobiEigen(Mx);
    var nCan = Math.min(px, py);
    var canCorr = [], xCoef = [], yCoef = [];
    var RyyInv = matInverse(Ryy);
    var Ryx = transpose(Rxy);
    for (var d = 0; d < nCan; d++) {
      var rc = Math.sqrt(Math.max(eig.values[d], 0));
      canCorr.push(rc);
      var aVec = RxxIH.map(function (row) { return sum(row.map(function (v, jj) { return v * eig.vectors[d][jj]; })); });
      var tmp = Ryx.map(function (row) { return sum(row.map(function (v, jj) { return v * aVec[jj]; })); });
      var bVec = RyyInv.map(function (row) { return sum(row.map(function (v, jj) { return v * tmp[jj]; })); });
      if (rc > 1e-12) bVec = bVec.map(function (v) { return v / rc; });
      var mi = 0;
      aVec.forEach(function (v, ii) { if (Math.abs(v) > Math.abs(aVec[mi])) mi = ii; });
      if (aVec[mi] < 0) { aVec = aVec.map(function (v) { return -v; }); bVec = bVec.map(function (v) { return -v; }); }
      xCoef.push(aVec); yCoef.push(bVec);
    }
    var st = { canonicalCorrelations: canCorr, xCoefficients: xCoef, yCoefficients: yCoef,
      eigenvalues: eig.values.slice(0, nCan), n: n };
    return { title: "正準相関分析", stat: st, display: [
      { caption: "正準相関係数", headers: ["正準変量ペア", "正準相関係数", "二乗"],
        rows: canCorr.map(function (v, dd) { return ["ペア" + (dd + 1), v, v * v]; }) },
      { caption: "X側の標準化正準係数", headers: ["変数"].concat(canCorr.map(function (_, dd) { return "第" + (dd + 1) + "正準変量"; })),
        rows: ix.map(function (ri, jj) { return [labels[ri]].concat(xCoef.map(function (cc) { return cc[jj]; })); }) },
      { caption: "Y側の標準化正準係数", headers: ["変数"].concat(canCorr.map(function (_, dd) { return "第" + (dd + 1) + "正準変量"; })),
        rows: iy.map(function (ri, jj) { return [labels[ri]].concat(yCoef.map(function (cc) { return cc[jj]; })); }) } ],
      notes: ["先頭 " + px + " 列を X 群、残り " + py + " 列を Y 群として計算しています。係数は標準化された変数に対するものです。"] };
  }

  /* ================= v3-C6. 数量化1類 ================= */
  function quantification1(y, catCols, labels) {
    var yy = cleanNums(y), n = yy.length;
    if (catCols.length < 1) throw new Error("カテゴリ変数が1つ以上必要です");
    labels = labels || catCols.map(function (_, i) { return "項目" + (i + 1); });
    var dummyCols = [], dummyNames = [], itemInfo = [];
    catCols.forEach(function (col, ci) {
      if (col.length !== n) throw new Error("件数が一致しません");
      var levels = [];
      col.forEach(function (v) { var s = String(v); if (levels.indexOf(s) < 0) levels.push(s); });
      var startIdx = dummyCols.length;
      levels.slice(1).forEach(function (lv) {
        dummyCols.push(col.map(function (v) { return String(v) === lv ? 1 : 0; }));
        dummyNames.push(labels[ci] + "=" + lv);
      });
      itemInfo.push({ label: labels[ci], levels: levels, start: startIdx, count: levels.length - 1 });
    });
    var res = regression(yy, dummyCols, dummyNames);
    var beta = res.stat.coefficients;
    var rows = [], scores = {};
    itemInfo.forEach(function (info) {
      var catScores = {};
      catScores[info.levels[0]] = 0;
      var vals = [0];
      for (var t = 0; t < info.count; t++) {
        catScores[info.levels[t + 1]] = beta[1 + info.start + t];
        vals.push(beta[1 + info.start + t]);
      }
      scores[info.label] = catScores;
      rows.push([info.label, info.levels.join(", "), Math.max.apply(null, vals) - Math.min.apply(null, vals)]);
    });
    var st = { coefficients: beta, se: res.stat.se, t: res.stat.t, p: res.stat.p,
      r2: res.stat.r2, adjR2: res.stat.adjR2, F: res.stat.F, pF: res.stat.pF,
      categoryScores: scores, ranges: rows.map(function (r) { return r[2]; }),
      dummyNames: dummyNames, fitted: res.stat.fitted, n: n };
    var disp = res.display.slice();
    disp.push({ caption: "カテゴリ数量（基準カテゴリ=0）とレンジ",
      headers: ["項目", "カテゴリ", "レンジ"], rows: rows });
    return { title: "数量化1類（カテゴリカル回帰）", stat: st, display: disp,
      notes: ["各項目の最初のカテゴリを基準（数量0）としてダミー変数化し、重回帰分析と等価な計算をしています。"] };
  }

  /* ================= v3-C7. 線形混合モデル（ランダム切片） ================= */
  function mixedModel(groupIds, y, xCols, labels) {
    var yy = cleanNums(y), n = yy.length;
    var cols = xCols.map(cleanNums);
    cols.forEach(function (c) { if (c.length !== n) throw new Error("件数が一致しません"); });
    var kx = cols.length;
    labels = labels || cols.map(function (_, i) { return "x" + (i + 1); });
    var groups = [], gIndex = new Map();
    groupIds.forEach(function (g) {
      if (!gIndex.has(g)) { gIndex.set(g, groups.length); groups.push([]); }
    });
    groupIds.forEach(function (g, i) { groups[gIndex.get(g)].push(i); });
    var G = groups.length;
    if (G < 2) throw new Error("グループが2つ以上必要です");
    var X = [];
    for (var i = 0; i < n; i++) {
      var row = [1];
      for (var j = 0; j < kx; j++) row.push(cols[j][i]);
      X.push(row);
    }
    var p = kx + 1;
    var sigma2 = variance(yy), tau2 = sigma2 / 2;
    var beta = new Array(p).fill(0);
    function glsBeta(s2, t2) {
      var XtVX = [], XtVy = new Array(p).fill(0), a, b;
      for (a = 0; a < p; a++) XtVX.push(new Array(p).fill(0));
      groups.forEach(function (idxs) {
        var ni = idxs.length;
        var w = t2 / (s2 * (s2 + ni * t2));
        var colSumsX = new Array(p).fill(0), sumY = 0;
        idxs.forEach(function (ii2) {
          for (a = 0; a < p; a++) colSumsX[a] += X[ii2][a];
          sumY += yy[ii2];
        });
        idxs.forEach(function (ii2) {
          for (a = 0; a < p; a++) {
            XtVy[a] += X[ii2][a] * yy[ii2] / s2 - w * colSumsX[a] * yy[ii2];
            for (b = 0; b < p; b++) XtVX[a][b] += X[ii2][a] * X[ii2][b] / s2 - w * colSumsX[a] * X[ii2][b];
          }
        });
      });
      var inv = matInverse(XtVX);
      if (!inv) return null;
      return { beta: inv.map(function (row) { return sum(row.map(function (v, jj) { return v * XtVy[jj]; })); }), cov: inv };
    }
    var llPrev = -Infinity, ll = NaN, fit = null, iter = 0;
    for (iter = 0; iter < 3000; iter++) {
      fit = glsBeta(sigma2, tau2);
      if (!fit) throw new Error("GLS の計算に失敗しました");
      beta = fit.beta;
      var sseAcc = 0, tauAcc = 0;
      groups.forEach(function (idxs) {
        var ni = idxs.length;
        var resid = idxs.map(function (ii) {
          return yy[ii] - sum(X[ii].map(function (v, jj) { return v * beta[jj]; }));
        });
        var denom = sigma2 + ni * tau2;
        var bHat = tau2 * sum(resid) / denom;
        var bVar = tau2 * sigma2 / denom;
        var ss = 0;
        resid.forEach(function (r) { ss += Math.pow(r - bHat, 2); });
        sseAcc += ss + ni * bVar;
        tauAcc += bHat * bHat + bVar;
      });
      var newS2 = sseAcc / n, newT2 = tauAcc / G;
      ll = 0;
      groups.forEach(function (idxs) {
        var ni = idxs.length;
        var resid = idxs.map(function (ii) {
          return yy[ii] - sum(X[ii].map(function (v, jj) { return v * beta[jj]; }));
        });
        var denom = newS2 + ni * newT2;
        var quad = sum(resid.map(function (r) { return r * r; })) / newS2
          - newT2 * Math.pow(sum(resid), 2) / (newS2 * denom);
        ll += -0.5 * (ni * Math.log(2 * Math.PI) + (ni - 1) * Math.log(newS2) + Math.log(denom) + quad);
      });
      var done = Math.abs(ll - llPrev) < 1e-10;
      sigma2 = newS2; tau2 = newT2; llPrev = ll;
      if (done && iter > 5) break;
    }
    fit = glsBeta(sigma2, tau2);
    beta = fit.beta;
    var se = fit.cov.map(function (row, ii) { return Math.sqrt(Math.max(row[ii], 0)); });
    var z = beta.map(function (bv, ii) { return bv / se[ii]; });
    var pv = z.map(function (zv) { return 2 * (1 - normCdf(Math.abs(zv))); });
    var names = ["切片"].concat(labels);
    var st = { coefficients: beta, se: se, z: z, p: pv, sigma2: sigma2, tau2: tau2,
      logLik: ll, nGroups: G, n: n, iterations: iter + 1 };
    return { title: "線形混合モデル（ランダム切片、ML推定）", stat: st, display: [
      { caption: "固定効果", headers: ["変数", "係数", "標準誤差", "z値", "p値"],
        rows: names.map(function (nm, ii) { return [nm, beta[ii], se[ii], z[ii], pv[ii]]; }) },
      { caption: "分散成分", headers: ["項目", "推定値"], rows: [
        ["グループ間分散（ランダム切片）", tau2],
        ["残差分散", sigma2],
        ["対数尤度", ll],
        ["グループ数", G], ["観測数", n] ] } ],
      notes: ["EM アルゴリズムによる最尤推定です（statsmodels MixedLM の reml=False と同じ推定量）。p値は標準正規分布に基づきます。"] };
  }

  /* ================= v3-C8. 古典的多次元尺度法 ================= */
  function classicalMDS(cols, labels, opts) {
    opts = opts || {};
    var ndim = opts.nDims || 2;
    var cs = pairedCols(cols), k = cs.length;
    var n = cs[0].length;
    if (n < 3) throw new Error("観測が3件以上必要です");
    var D = [], i, j, a;
    for (i = 0; i < n; i++) {
      D.push([]);
      for (j = 0; j < n; j++) {
        var s = 0;
        for (a = 0; a < k; a++) s += Math.pow(cs[a][i] - cs[a][j], 2);
        D[i].push(Math.sqrt(s));
      }
    }
    var D2 = D.map(function (row) { return row.map(function (v) { return v * v; }); });
    var rowMeans = D2.map(function (r) { return mean(r); }), grand = mean(rowMeans);
    var B = D2.map(function (row, ii) {
      return row.map(function (v, jj) { return -0.5 * (v - rowMeans[ii] - rowMeans[jj] + grand); });
    });
    var eig = jacobiEigen(B);
    var coords = [];
    for (i = 0; i < n; i++) {
      var crow = [];
      for (j = 0; j < ndim; j++) crow.push(eig.vectors[j][i] * Math.sqrt(Math.max(eig.values[j], 0)));
      coords.push(crow);
    }
    var num = 0, den = 0;
    for (i = 0; i < n; i++) for (j = i + 1; j < n; j++) {
      var dh = 0;
      for (a = 0; a < ndim; a++) dh += Math.pow(coords[i][a] - coords[j][a], 2);
      dh = Math.sqrt(dh);
      num += Math.pow(D[i][j] - dh, 2);
      den += D[i][j] * D[i][j];
    }
    var stress = Math.sqrt(num / den);
    var st = { coordinates: coords, eigenvalues: eig.values.slice(0, ndim), stress: stress, nDims: ndim };
    return { title: "多次元尺度法（古典的MDS）", stat: st, display: [
      { caption: "配置座標（" + ndim + "次元、ストレス1 = " + stress.toPrecision(4) + "）",
        headers: ["観測"].concat(coords[0].map(function (_, jj) { return "次元" + (jj + 1); })),
        rows: coords.map(function (r, ii) { return ["観測" + (ii + 1)].concat(r); }) },
      { caption: "固有値", headers: ["次元", "固有値"],
        rows: st.eigenvalues.map(function (v, jj) { return ["次元" + (jj + 1), v]; }) } ],
      notes: ["ユークリッド距離に対する古典的（計量）MDSです。座標の符号・回転には任意性があります。"] };
  }


  /* ================= v3-D1. カプラン=マイヤー推定 ================= */
  function kaplanMeier(times, events) {
    var tt = cleanNums(times), ee = cleanNums(events);
    if (tt.length !== ee.length || tt.length < 2) throw new Error("時間とイベントの件数が一致し、2件以上必要です");
    ee.forEach(function (v) { if (v !== 0 && v !== 1) throw new Error("イベントは 0/1（1=イベント発生、0=打ち切り）にしてください"); });
    var eventTimes = [];
    tt.forEach(function (v, i) { if (ee[i] === 1 && eventTimes.indexOf(v) < 0) eventTimes.push(v); });
    eventTimes.sort(function (a, b) { return a - b; });
    var S = 1, rows = [], surv = [], ses = [], greenwoodSum = 0, median = null;
    var ciLo = [], ciHi = [];
    eventTimes.forEach(function (t) {
      var nRisk = 0, d = 0, i;
      for (i = 0; i < tt.length; i++) {
        if (tt[i] >= t) nRisk++;
        if (tt[i] === t && ee[i] === 1) d++;
      }
      S *= (1 - d / nRisk);
      if (nRisk > d) greenwoodSum += d / (nRisk * (nRisk - d));
      var se = S * Math.sqrt(greenwoodSum);
      var lo = Math.max(0, S - 1.96 * se), hi = Math.min(1, S + 1.96 * se);
      surv.push(S); ses.push(se); ciLo.push(lo); ciHi.push(hi);
      if (median === null && S <= 0.5) median = t;
      rows.push([t, nRisk, d, S, se, lo, hi]);
    });
    var st = { times: eventTimes, survival: surv, se: ses, ciLower: ciLo, ciUpper: ciHi, median: median };
    return { title: "カプラン=マイヤー推定", stat: st, display: [
      { caption: "生存関数（中央生存時間: " + (median === null ? "到達せず" : median) + "）",
        headers: ["時間", "リスク集合", "イベント数", "生存確率", "標準誤差（Greenwood）", "95%CI下限", "95%CI上限"], rows: rows } ],
      notes: ["信頼区間は Greenwood の標準誤差による正規近似（0〜1で切り取り）です。中央生存時間は生存確率が0.5以下になる最初の時間です。"],
      chart: { type: "step", times: eventTimes, values: surv, label: "生存確率" } };
  }

  /* ================= v3-D2. ログランク検定 ================= */
  function logrankTest(times, events, group) {
    var tt = cleanNums(times), ee = cleanNums(events), gg = cleanNums(group);
    if (tt.length !== ee.length || tt.length !== gg.length) throw new Error("件数が一致しません");
    ee.forEach(function (v) { if (v !== 0 && v !== 1) throw new Error("イベントは 0/1 にしてください"); });
    var gvals = [];
    gg.forEach(function (v) { if (gvals.indexOf(v) < 0) gvals.push(v); });
    if (gvals.length !== 2) throw new Error("グループは2群にしてください");
    var eventTimes = [];
    tt.forEach(function (v, i) { if (ee[i] === 1 && eventTimes.indexOf(v) < 0) eventTimes.push(v); });
    eventTimes.sort(function (a, b) { return a - b; });
    var O1 = 0, E1 = 0, V = 0;
    eventTimes.forEach(function (t) {
      var n1 = 0, n2 = 0, d1 = 0, d2 = 0, i;
      for (i = 0; i < tt.length; i++) {
        if (tt[i] >= t) { if (gg[i] === gvals[0]) n1++; else n2++; }
        if (tt[i] === t && ee[i] === 1) { if (gg[i] === gvals[0]) d1++; else d2++; }
      }
      var n = n1 + n2, d = d1 + d2;
      if (n === 0) return;
      O1 += d1;
      E1 += d * n1 / n;
      if (n > 1) V += n1 * n2 * d * (n - d) / (n * n * (n - 1));
    });
    var stat = Math.pow(O1 - E1, 2) / V;
    var p = chi2Sf(stat, 1);
    var st = { statistic: stat, p: p, observed1: O1, expected1: E1, variance: V };
    return { title: "ログランク検定", stat: st, display: [
      { caption: "検定結果（群 " + gvals[0] + " の観測イベント数 O=" + O1 + "、期待値 E=" + E1.toPrecision(4) + "）",
        headers: ["カイ二乗統計量", "自由度", "p値"], rows: [[stat, 1, p]] } ],
      notes: ["2群の生存曲線全体を比較する検定です（lifelines の logrank_test と同じ統計量）。"] };
  }

  /* ================= v3-D3. Cox比例ハザード回帰 ================= */
  function coxRegression(times, events, xCols, labels) {
    var tt = cleanNums(times), ee = cleanNums(events), n = tt.length;
    var cols = xCols.map(cleanNums);
    cols.forEach(function (c) { if (c.length !== n) throw new Error("件数が一致しません"); });
    var p = cols.length;
    labels = labels || cols.map(function (_, i) { return "x" + (i + 1); });
    var X = [];
    for (var i = 0; i < n; i++) {
      var row = [];
      for (var j = 0; j < p; j++) row.push(cols[j][i]);
      X.push(row);
    }
    var eventTimes = [];
    tt.forEach(function (v, ii) { if (ee[ii] === 1 && eventTimes.indexOf(v) < 0) eventTimes.push(v); });
    eventTimes.sort(function (a, b) { return a - b; });
    function llGradInfo(beta) {
      var ll = 0, grad = new Array(p).fill(0), info = [], a, b;
      for (a = 0; a < p; a++) info.push(new Array(p).fill(0));
      eventTimes.forEach(function (t) {
        var sw = 0, sx = new Array(p).fill(0), sxx = [], ii;
        for (a = 0; a < p; a++) sxx.push(new Array(p).fill(0));
        for (ii = 0; ii < n; ii++) {
          if (tt[ii] < t) continue;
          var eta = sum(X[ii].map(function (v, jj) { return v * beta[jj]; }));
          var w = Math.exp(eta);
          sw += w;
          for (a = 0; a < p; a++) {
            sx[a] += w * X[ii][a];
            for (b = 0; b < p; b++) sxx[a][b] += w * X[ii][a] * X[ii][b];
          }
        }
        var d = 0;
        for (ii = 0; ii < n; ii++) {
          if (tt[ii] === t && ee[ii] === 1) {
            d++;
            ll += sum(X[ii].map(function (v, jj) { return v * beta[jj]; }));
            for (a = 0; a < p; a++) grad[a] += X[ii][a];
          }
        }
        ll -= d * Math.log(sw);
        for (a = 0; a < p; a++) {
          grad[a] -= d * sx[a] / sw;
          for (b = 0; b < p; b++) info[a][b] += d * (sxx[a][b] / sw - sx[a] * sx[b] / (sw * sw));
        }
      });
      return { ll: ll, grad: grad, info: info };
    }
    var beta = new Array(p).fill(0), iterCount = 0;
    for (var iter = 0; iter < 100; iter++) {
      iterCount = iter + 1;
      var cur = llGradInfo(beta);
      var inv = matInverse(cur.info);
      if (!inv) throw new Error("推定が発散しました");
      var delta = inv.map(function (row) { return sum(row.map(function (v, jj) { return v * cur.grad[jj]; })); });
      var mx = 0;
      for (var j2 = 0; j2 < p; j2++) { beta[j2] += delta[j2]; mx = Math.max(mx, Math.abs(delta[j2])); }
      if (mx < 1e-9) break;
    }
    var fin = llGradInfo(beta);
    var cov = matInverse(fin.info);
    if (!cov) throw new Error("標準誤差を計算できませんでした");
    var se = cov.map(function (row, ii) { return Math.sqrt(Math.max(row[ii], 0)); });
    var z = beta.map(function (bv, ii) { return bv / se[ii]; });
    var pv = z.map(function (zv) { return 2 * (1 - normCdf(Math.abs(zv))); });
    var hr = beta.map(function (bv) { return Math.exp(bv); });
    var hrLo = beta.map(function (bv, ii) { return Math.exp(bv - 1.96 * se[ii]); });
    var hrHi = beta.map(function (bv, ii) { return Math.exp(bv + 1.96 * se[ii]); });
    var llNull = llGradInfo(new Array(p).fill(0)).ll;
    var st = { coefficients: beta, se: se, z: z, p: pv, hazardRatio: hr,
      hrLower: hrLo, hrUpper: hrHi, logLik: fin.ll, logLikNull: llNull, n: n,
      nEvents: sum(ee) };
    return { title: "Cox比例ハザード回帰", stat: st, display: [
      { caption: "係数（タイは Breslow 近似）", headers: ["変数", "係数", "標準誤差", "z値", "p値", "ハザード比", "HR 95%CI下限", "HR 95%CI上限"],
        rows: labels.map(function (lb, ii) { return [lb, beta[ii], se[ii], z[ii], pv[ii], hr[ii], hrLo[ii], hrHi[ii]]; }) },
      { caption: "モデルの要約", headers: ["項目", "値"], rows: [
        ["対数部分尤度", fin.ll], ["null対数部分尤度", llNull], ["イベント数", sum(ee)], ["観測数", n] ] } ],
      notes: ["部分尤度を Newton 法で最大化しています（statsmodels PHReg、ties='breslow' と同じ定義）。"] };
  }

  /* ================= v3-D4. 移動平均・指数平滑 ================= */
  function movingAverage(data, window) {
    var a = cleanNums(data), n = a.length;
    window = window || 3;
    if (window < 2 || window > n) throw new Error("ウィンドウ幅は2〜データ件数にしてください");
    var rows = [], ma = [];
    for (var i = 0; i < n; i++) {
      var v = null;
      if (i >= window - 1) {
        var s = 0;
        for (var j = 0; j < window; j++) s += a[i - j];
        v = s / window;
      }
      ma.push(v);
      rows.push([i + 1, a[i], v === null ? "" : v]);
    }
    var st = { ma: ma, window: window };
    return { title: "移動平均", stat: st, display: [
      { caption: "後方移動平均（幅 " + window + "）", headers: ["時点", "値", "移動平均"], rows: rows } ],
      notes: ["移動平均はその時点を含む過去 " + window + " 件の平均です（pandas rolling(window).mean() と同じ定義）。"],
      chart: { type: "timeseries", values: a, fitted: ma, label: "移動平均" } };
  }
  function nelderMead(fn, x0, step) {
    var n = x0.length, pts = [x0.slice()], i;
    for (i = 0; i < n; i++) {
      var p = x0.slice();
      p[i] += step && step[i] ? step[i] : 0.05;
      pts.push(p);
    }
    var vals = pts.map(fn);
    function centroid(exclude) {
      var c = new Array(n).fill(0);
      pts.forEach(function (pt, ii) { if (ii !== exclude) pt.forEach(function (v, jj) { c[jj] += v / n; }); });
      return c;
    }
    for (var iter = 0; iter < 2000; iter++) {
      var order = pts.map(function (_, ii) { return ii; }).sort(function (a, b) { return vals[a] - vals[b]; });
      pts = order.map(function (ii) { return pts[ii]; });
      vals = order.map(function (ii) { return vals[ii]; });
      if (Math.abs(vals[n] - vals[0]) < 1e-12) break;
      var cen = centroid(n);
      var xr = cen.map(function (v, jj) { return v + (v - pts[n][jj]); });
      var fr = fn(xr);
      if (fr < vals[0]) {
        var xe = cen.map(function (v, jj) { return v + 2 * (xr[jj] - v); });
        var fe = fn(xe);
        if (fe < fr) { pts[n] = xe; vals[n] = fe; } else { pts[n] = xr; vals[n] = fr; }
      } else if (fr < vals[n - 1]) { pts[n] = xr; vals[n] = fr; }
      else {
        var xc = cen.map(function (v, jj) { return v + 0.5 * (pts[n][jj] - v); });
        var fc = fn(xc);
        if (fc < vals[n]) { pts[n] = xc; vals[n] = fc; }
        else {
          for (i = 1; i <= n; i++) {
            pts[i] = pts[i].map(function (v, jj) { return pts[0][jj] + 0.5 * (v - pts[0][jj]); });
            vals[i] = fn(pts[i]);
          }
        }
      }
    }
    var bi = 0;
    vals.forEach(function (v, ii) { if (v < vals[bi]) bi = ii; });
    return { x: pts[bi], f: vals[bi] };
  }
  function expSmoothing(data, opts) {
    opts = opts || {};
    var model = opts.model || "ses";
    var a = cleanNums(data), n = a.length;
    if (n < 3) throw new Error("データが3件以上必要です");
    function fitSES(alpha) {
      var level = a[0], sse = 0, fitted = [null];
      for (var i = 1; i < n; i++) {
        fitted.push(level);
        sse += Math.pow(a[i] - level, 2);
        level = alpha * a[i] + (1 - alpha) * level;
      }
      return { sse: sse, fitted: fitted, level: level };
    }
    if (model === "ses") {
      var best = null;
      for (var ai = 1; ai < 200; ai++) {
        var al = ai / 200;
        var f = fitSES(al);
        if (!best || f.sse < best.sse) best = { alpha: al, sse: f.sse, fitted: f.fitted, level: f.level };
      }
      var lo = Math.max(0.001, best.alpha - 0.01), hi = Math.min(0.999, best.alpha + 0.01);
      for (var gi = 0; gi < 60; gi++) {
        var m1 = lo + 0.382 * (hi - lo), m2 = lo + 0.618 * (hi - lo);
        if (fitSES(m1).sse < fitSES(m2).sse) hi = m2; else lo = m1;
      }
      var alphaF = (lo + hi) / 2, fitF = fitSES(alphaF);
      var st1 = { alpha: alphaF, sse: fitF.sse, fitted: fitF.fitted, forecast: [fitF.level] };
      return { title: "指数平滑（単純指数平滑 SES）", stat: st1, display: [
        { caption: "パラメータと適合", headers: ["項目", "値"], rows: [
          ["平滑化パラメータ α", alphaF], ["一期先予測（次期）", fitF.level], ["残差平方和", fitF.sse] ] },
        { caption: "時系列と平滑値", headers: ["時点", "値", "平滑値（1期前予測）"],
          rows: a.map(function (v, ii) { return [ii + 1, v, fitF.fitted[ii] === null ? "" : fitF.fitted[ii]]; }) } ],
        notes: ["初期水準は先頭値に固定し、α は1期先予測誤差の平方和を最小化するよう推定しています（statsmodels SimpleExpSmoothing の初期値固定フィットと一致）。"],
        chart: { type: "timeseries", values: a, fitted: fitF.fitted, label: "SES" } };
    }
    function fitHolt(params) {
      var alpha = params[0], betaS = params[1];
      if (alpha <= 0.001 || alpha >= 0.999 || betaS <= 0.001 || betaS >= 0.999) return { sse: Infinity, fitted: [] };
      var level = a[0], trend = a[1] - a[0], sse = 0, fitted = [null];
      for (var i = 1; i < n; i++) {
        var pred = level + trend;
        fitted.push(pred);
        sse += Math.pow(a[i] - pred, 2);
        var newLevel = alpha * a[i] + (1 - alpha) * pred;
        trend = betaS * (newLevel - level) + (1 - betaS) * trend;
        level = newLevel;
      }
      return { sse: sse, fitted: fitted, level: level, trend: trend };
    }
    var opt = nelderMead(function (pp) { return fitHolt(pp).sse; }, [0.3, 0.1], [0.1, 0.05]);
    var fh = fitHolt(opt.x);
    var st2 = { alpha: opt.x[0], beta: opt.x[1], sse: fh.sse, fitted: fh.fitted,
      forecast: [fh.level + fh.trend] };
    return { title: "指数平滑（Holt 法）", stat: st2, display: [
      { caption: "パラメータと適合", headers: ["項目", "値"], rows: [
        ["α（水準）", opt.x[0]], ["β（トレンド）", opt.x[1]],
        ["一期先予測（次期）", fh.level + fh.trend], ["残差平方和", fh.sse] ] },
      { caption: "時系列と予測値", headers: ["時点", "値", "1期前予測"],
        rows: a.map(function (v, ii) { return [ii + 1, v, fh.fitted[ii] === null ? "" : fh.fitted[ii]]; }) } ],
      notes: ["加法トレンドの Holt 法です。初期水準は先頭値、初期トレンドは先頭2点の差とし、パラメータは1期先予測誤差平方和の最小化で推定しています。", "statsmodels の Holt は状態空間パラメータ化で当てはめ値の定義が異なるため、本実装は教科書の再帰式による参照計算と照合しています。"],
      chart: { type: "timeseries", values: a, fitted: fh.fitted, label: "Holt" } };
  }

  /* ================= v3-D5. 自己相関 ACF / PACF ================= */
  function acfPacf(data, nlags) {
    var a = cleanNums(data), n = a.length;
    nlags = nlags || Math.min(10, Math.floor(n / 4));
    if (n < 10) throw new Error("データが10件以上必要です");
    if (nlags < 1 || nlags >= n) throw new Error("ラグ数が不正です");
    var m = mean(a), dev = a.map(function (v) { return v - m; });
    var ssTot = sum(dev.map(function (v) { return v * v; }));
    var c0 = ssTot / n;
    var acf = [1], k, i;
    for (k = 1; k <= nlags; k++) {
      var s = 0;
      for (i = k; i < n; i++) s += dev[i] * dev[i - k];
      acf.push(s / n / c0);
    }
    var rAdj = [1];
    for (k = 1; k <= nlags; k++) {
      var s2 = 0;
      for (i = k; i < n; i++) s2 += dev[i] * dev[i - k];
      rAdj.push((s2 / (n - k)) / c0);
    }
    var pacf = [1], phi = [];
    for (k = 1; k <= nlags; k++) {
      var num = rAdj[k], den = 1, j;
      for (j = 0; j < k - 1; j++) { num -= phi[j] * rAdj[k - 1 - j]; den -= phi[j] * rAdj[j + 1]; }
      var phikk = num / den;
      var newPhi = [];
      for (j = 0; j < k - 1; j++) newPhi.push(phi[j] - phikk * phi[k - 2 - j]);
      newPhi.push(phikk);
      phi = newPhi;
      pacf.push(phikk);
    }
    var bound = 1.96 / Math.sqrt(n);
    var st = { acf: acf, pacf: pacf, nlags: nlags, bound: bound, n: n };
    return { title: "自己相関（ACF・PACF）", stat: st, display: [
      { caption: "ACF と PACF（95%目安 ±" + bound.toPrecision(3) + "）",
        headers: ["ラグ", "ACF", "PACF"],
        rows: acf.map(function (v, kk) { return [kk, v, pacf[kk]]; }) } ],
      notes: ["ACF は分母を全期間でそろえた定義（statsmodels acf の既定）、PACF は調整済み Yule-Walker 法（pacf の 'ywadjusted'）です。"] };
  }

  /* ================= v3-D6. 単位根検定 ADF ================= */
  var ADF_CV_C = { "1%": [-3.43035, -6.5393, -16.786, -79.433], "5%": [-2.86154, -2.8903, -4.234, -40.04], "10%": [-2.56677, -1.5384, -2.809, 0] };
  function adfTest(data, maxlag) {
    maxlag = (maxlag === undefined || maxlag === null) ? 1 : maxlag;
    var a = cleanNums(data), n = a.length;
    if (n < maxlag + 10) throw new Error("データが不足しています");
    var rowsY = [], rowsX = [], t;
    for (t = maxlag + 1; t < n; t++) {
      rowsY.push(a[t] - a[t - 1]);
      var row = [1, a[t - 1]];
      for (var i = 1; i <= maxlag; i++) row.push(a[t - i] - a[t - i - 1]);
      rowsX.push(row);
    }
    var fit = solveOLS(rowsY, rowsX);
    var stat = fit.beta[1] / fit.se[1];
    var nobs = rowsY.length;
    function cvAt(level) {
      var cf = ADF_CV_C[level];
      return cf[0] + cf[1] / nobs + cf[2] / (nobs * nobs) + cf[3] / (nobs * nobs * nobs);
    }
    var cv1 = cvAt("1%"), cv5 = cvAt("5%"), cv10 = cvAt("10%");
    // p値は臨界値3点を通る log(p) の2次補間による近似（MacKinnon p値の簡易近似）
    var xs3 = [cv1, cv5, cv10], ys3 = [Math.log(0.01), Math.log(0.05), Math.log(0.10)];
    var d01 = (ys3[1] - ys3[0]) / (xs3[1] - xs3[0]);
    var d12 = (ys3[2] - ys3[1]) / (xs3[2] - xs3[1]);
    var qa = (d12 - d01) / (xs3[2] - xs3[0]);
    var qb = d01 - qa * (xs3[0] + xs3[1]);
    var qc = ys3[0] - qa * xs3[0] * xs3[0] - qb * xs3[0];
    var p = Math.exp(qa * stat * stat + qb * stat + qc);
    p = Math.min(0.99, Math.max(0.001, p));
    var st = { statistic: stat, p: p, cv1: cv1, cv5: cv5, cv10: cv10, lags: maxlag, nobs: nobs };
    return { title: "単位根検定（ADF）", stat: st, display: [
      { caption: "検定結果（定数項あり、ラグ " + maxlag + "、観測数 " + nobs + "）",
        headers: ["ADF統計量", "p値（MacKinnon近似）", "1%臨界値", "5%臨界値", "10%臨界値"],
        rows: [[stat, p, cv1, cv5, cv10]] } ],
      notes: ["検定統計量と臨界値は statsmodels adfuller（MacKinnon応答曲面）と一致します。p値は臨界値3点を通る log(p) の2次補間による近似で、statsmodels の p値と差が出る場合があります（近似の限界）。"] };
  }

  /* ================= v3-D7. 曲線のあてはめ ================= */
  function curveFit(x, y, model, degree) {
    var xx = cleanNums(x), yy = cleanNums(y);
    if (xx.length !== yy.length || xx.length < 3) throw new Error("x・y の件数が一致し、3件以上必要です");
    degree = degree || 2;
    if (model === "exponential") {
      if (yy.some(function (v) { return v <= 0; })) throw new Error("指数モデルは y がすべて正の場合のみ使えます");
      var XE = xx.map(function (v) { return [1, v]; });
      var fitE = solveOLS(yy.map(function (v) { return Math.log(v); }), XE);
      var predE = function (v) { return Math.exp(fitE.beta[0] + fitE.beta[1] * v); };
      var stE = { coefficients: fitE.beta, se: fitE.se, r2Log: fitE.r2,
        a: Math.exp(fitE.beta[0]), b: fitE.beta[1], fitted: xx.map(predE) };
      return { title: "曲線のあてはめ（指数関数 y = a·e^{bx}）", stat: stE, display: [
        { caption: "パラメータ（log y への線形回帰）", headers: ["項目", "値"], rows: [
          ["a = exp(切片)", stE.a], ["b", stE.b], ["決定係数（log スケール）", fitE.r2] ] },
        { caption: "観測値とあてはめ値", headers: ["x", "y", "あてはめ値"],
          rows: xx.map(function (v, i) { return [v, yy[i], stE.fitted[i]]; }) } ],
        notes: ["y の対数を取って線形回帰に帰着させています。"] };
    }
    if (model === "logarithmic") {
      if (xx.some(function (v) { return v <= 0; })) throw new Error("対数モデルは x がすべて正の場合のみ使えます");
      var XL = xx.map(function (v) { return [1, Math.log(v)]; });
      var fitL = solveOLS(yy, XL);
      var predL = function (v) { return fitL.beta[0] + fitL.beta[1] * Math.log(v); };
      var stL = { coefficients: fitL.beta, se: fitL.se, r2: fitL.r2, fitted: xx.map(predL) };
      return { title: "曲線のあてはめ（対数関数 y = a + b·log x）", stat: stL, display: [
        { caption: "パラメータ", headers: ["項目", "値"], rows: [
          ["a（切片）", fitL.beta[0]], ["b", fitL.beta[1]], ["決定係数 R²", fitL.r2] ] },
        { caption: "観測値とあてはめ値", headers: ["x", "y", "あてはめ値"],
          rows: xx.map(function (v, i) { return [v, yy[i], stL.fitted[i]]; }) } ],
        notes: ["log x を説明変数とする線形回帰です。"] };
    }
    if (model === "power") {
      if (xx.some(function (v) { return v <= 0; }) || yy.some(function (v) { return v <= 0; })) {
        throw new Error("べき乗モデルは x・y がすべて正の場合のみ使えます");
      }
      var XP = xx.map(function (v) { return [1, Math.log(v)]; });
      var fitP = solveOLS(yy.map(function (v) { return Math.log(v); }), XP);
      var predP = function (v) { return Math.exp(fitP.beta[0]) * Math.pow(v, fitP.beta[1]); };
      var stP = { coefficients: fitP.beta, a: Math.exp(fitP.beta[0]), b: fitP.beta[1],
        r2Log: fitP.r2, fitted: xx.map(predP) };
      return { title: "曲線のあてはめ（べき乗関数 y = a·x^b）", stat: stP, display: [
        { caption: "パラメータ（両対数回帰）", headers: ["項目", "値"], rows: [
          ["a = exp(切片)", stP.a], ["b", stP.b], ["決定係数（log スケール）", fitP.r2] ] },
        { caption: "観測値とあてはめ値", headers: ["x", "y", "あてはめ値"],
          rows: xx.map(function (v, i) { return [v, yy[i], stP.fitted[i]]; }) } ],
        notes: ["両辺の対数を取って線形回帰に帰着させています。"] };
    }
    var XPoly = xx.map(function (v) {
      var row = [1];
      for (var d = 1; d <= degree; d++) row.push(Math.pow(v, d));
      return row;
    });
    var fitPoly = solveOLS(yy, XPoly);
    var stPoly = { coefficients: fitPoly.beta, se: fitPoly.se, r2: fitPoly.r2, fitted: fitPoly.fitted, degree: degree };
    return { title: "曲線のあてはめ（" + degree + "次多項式）", stat: stPoly, display: [
      { caption: "係数", headers: ["項", "係数", "標準誤差"],
        rows: fitPoly.beta.map(function (bv, i) { return [i === 0 ? "定数項" : "x^" + i, bv, fitPoly.se[i]]; }) },
      { caption: "適合", headers: ["項目", "値"], rows: [["決定係数 R²", fitPoly.r2]] },
      { caption: "観測値とあてはめ値", headers: ["x", "y", "あてはめ値"],
        rows: xx.map(function (v, i) { return [v, yy[i], fitPoly.fitted[i]]; }) } ],
      notes: ["最小二乗法による多項式回帰です（numpy.polyfit と同じ解）。"] };
  }

  /* ================= v3-D8. ROC曲線 ================= */
  function rocCurve(scores, labels01) {
    var ss = cleanNums(scores), yy = readBinary(labels01, "ROC のラベル");
    if (ss.length !== yy.length) throw new Error("スコアとラベルの件数が一致しません");
    var nPos = sum(yy), nNeg = yy.length - nPos;
    if (nPos === 0 || nNeg === 0) throw new Error("陽性・陰性の両方が必要です");
    var uniq = [];
    ss.forEach(function (v) { if (uniq.indexOf(v) < 0) uniq.push(v); });
    uniq.sort(function (a, b) { return b - a; });
    var thresholds = [Infinity].concat(uniq);
    var fpr = [], tpr = [], rows = [];
    thresholds.forEach(function (th) {
      var tp = 0, fp = 0, i;
      for (i = 0; i < ss.length; i++) {
        if (ss[i] >= th) { if (yy[i] === 1) tp++; else fp++; }
      }
      var t = tp / nPos, f = fp / nNeg;
      tpr.push(t); fpr.push(f);
      rows.push([th === Infinity ? "∞" : th, t, f, t - f]);
    });
    var auc = 0;
    for (var i2 = 1; i2 < fpr.length; i2++) {
      auc += (fpr[i2] - fpr[i2 - 1]) * (tpr[i2] + tpr[i2 - 1]) / 2;
    }
    var bestJ = -Infinity, bestTh = null;
    rows.forEach(function (r, i3) {
      if (i3 === 0) return;
      if (r[3] > bestJ) { bestJ = r[3]; bestTh = r[0]; }
    });
    var st = { auc: auc, thresholds: thresholds.map(function (v) { return v === Infinity ? null : v; }),
      fpr: fpr, tpr: tpr, youdenJ: bestJ, youdenThreshold: bestTh };
    return { title: "ROC曲線", stat: st, display: [
      { caption: "AUC と Youden 指数", headers: ["項目", "値"], rows: [
        ["AUC", auc], ["Youden 指数（最大の TPR−FPR）", bestJ], ["最適閾値", bestTh] ] },
      { caption: "閾値ごとの TPR・FPR", headers: ["閾値", "TPR（感度）", "FPR（1−特異度）", "Youden J"], rows: rows } ],
      notes: ["AUC は台形法で計算します（sklearn roc_auc_score と同じ定義）。スコアが閾値以上を陽性と判定します。"],
      chart: { type: "roc", fpr: fpr, tpr: tpr, label: "ROC曲線" } };
  }

  /* ================= v3-D9. 直交配列表 ================= */
  function orthogonalArray(type, nFactors) {
    var table, levels, name;
    function gfArray(p, dim) {
      var rowsCount = Math.pow(p, dim);
      var dirs = [];
      var total = Math.pow(p, dim);
      for (var v = 1; v < total; v++) {
        var digits = [], tmp = v;
        for (var d = 0; d < dim; d++) { digits.push(tmp % p); tmp = Math.floor(tmp / p); }
        var firstNz = -1;
        for (var d2 = dim - 1; d2 >= 0; d2--) { if (digits[d2] !== 0) { firstNz = d2; break; } }
        if (firstNz >= 0 && digits[firstNz] === 1) dirs.push(digits);
      }
      var arr = [];
      for (var r = 0; r < rowsCount; r++) {
        var rd = [], tmp2 = r;
        for (var d3 = 0; d3 < dim; d3++) { rd.push(tmp2 % p); tmp2 = Math.floor(tmp2 / p); }
        arr.push(dirs.map(function (dir) {
          var s = 0;
          for (var d4 = 0; d4 < dim; d4++) s += rd[d4] * dir[d4];
          return s % p + 1;
        }));
      }
      return arr;
    }
    if (type === "L4") { table = gfArray(2, 2); levels = 2; name = "L4 (2^3)"; }
    else if (type === "L8") { table = gfArray(2, 3); levels = 2; name = "L8 (2^7)"; }
    else if (type === "L9") { table = gfArray(3, 2); levels = 3; name = "L9 (3^4)"; }
    else if (type === "L16") { table = gfArray(2, 4); levels = 2; name = "L16 (2^15)"; }
    else if (type === "L27") { table = gfArray(3, 3); levels = 3; name = "L27 (3^13)"; }
    else if (type === "L12") {
      var seed = [1, 1, 0, 1, 1, 1, 0, 0, 0, 1, 0];
      table = [];
      for (var r2 = 0; r2 < 11; r2++) {
        var row = [];
        for (var c2 = 0; c2 < 11; c2++) row.push(seed[(c2 + r2) % 11] + 1);
        table.push(row);
      }
      table.push(new Array(11).fill(1));
      levels = 2; name = "L12 (2^11)";
    } else if (type === "L18") {
      table = [
        [1,1,1,1,1,1,1,1],[1,1,2,2,2,2,2,2],[1,1,3,3,3,3,3,3],
        [1,2,1,1,2,2,3,3],[1,2,2,2,3,3,1,1],[1,2,3,3,1,1,2,2],
        [1,3,1,2,1,3,2,3],[1,3,2,3,2,1,3,1],[1,3,3,1,3,2,1,2],
        [2,1,1,3,3,2,2,1],[2,1,2,1,1,3,3,2],[2,1,3,2,2,1,1,3],
        [2,2,1,2,3,1,3,2],[2,2,2,3,1,2,1,3],[2,2,3,1,2,3,2,1],
        [2,3,1,3,2,3,1,2],[2,3,2,1,3,1,2,3],[2,3,3,2,1,2,3,1]
      ];
      levels = 3; name = "L18 (2^1 × 3^7)";
    } else {
      throw new Error("未対応の直交配列表です");
    }
    var maxFactors = table[0].length;
    var nf = nFactors && nFactors >= 1 ? Math.min(nFactors, maxFactors) : maxFactors;
    table = table.map(function (row) { return row.slice(0, nf); });
    var orthogonal = true, i3, j3;
    for (i3 = 0; i3 < nf && orthogonal; i3++) for (j3 = i3 + 1; j3 < nf; j3++) {
      var counts = {};
      table.forEach(function (row) {
        var key = row[i3] + "-" + row[j3];
        counts[key] = (counts[key] || 0) + 1;
      });
      var lvI = {}, lvJ = {};
      table.forEach(function (row) { lvI[row[i3]] = 1; lvJ[row[j3]] = 1; });
      var expectKeys = Object.keys(lvI).length * Object.keys(lvJ).length;
      if (Object.keys(counts).length !== expectKeys) { orthogonal = false; break; }
      var vals = [];
      for (var key2 in counts) vals.push(counts[key2]);
      if (vals.some(function (v) { return v !== vals[0]; })) { orthogonal = false; break; }
    }
    var st = { table: table, orthogonal: orthogonal, runs: table.length, nFactors: nf, levels: levels };
    return { title: "直交配列表 " + name, stat: st, display: [
      { caption: "割り付け表（" + table.length + " 実験、因子数 " + nf + "、直交性検証: " + (orthogonal ? "OK（全ペアの水準組合せが均等）" : "NG") + "）",
        headers: ["実験No."].concat(table[0].map(function (_, jj) { return "因子" + (jj + 1); })),
        rows: table.map(function (row, ii) { return [ii + 1].concat(row); }) } ],
      notes: ["水準は 1 から振っています。L4/L8/L9/L16/L27 は有限体構成、L12 は Plackett-Burman 型、L18 は標準表の値です。表示と同時に全列ペアの直交性をプログラムで検証しています。"] };
  }

  /* ================= v3-D10. Shapiro-Wilk 検定（Royston AS R94） ================= */
  function shapiroWilk(data) {
    var a = sortedCopy(cleanNums(data)), n = a.length;
    if (n < 3 || n > 5000) throw new Error("Shapiro-Wilk検定は3〜5000件のデータ用です");
    var xbar = mean(a);
    var ss = sum(a.map(function (v) { return Math.pow(v - xbar, 2); }));
    if (ss === 0) throw new Error("分散が0のため検定できません");
    var m = [], i;
    for (i = 0; i < n; i++) m.push(normPpf((i + 1 - 0.375) / (n + 0.25)));
    var sumM2 = sum(m.map(function (v) { return v * v; }));
    var mNorm = Math.sqrt(sumM2);
    var c = m.map(function (v) { return v / mNorm; });
    var uu = 1 / Math.sqrt(n);
    function polyA() {
      return 0.221157 * uu - 0.147981 * Math.pow(uu, 2) - 2.071190 * Math.pow(uu, 3)
        + 4.434685 * Math.pow(uu, 4) - 2.706056 * Math.pow(uu, 5);
    }
    function polyB() {
      return 0.042981 * uu - 0.293762 * Math.pow(uu, 2) - 1.752461 * Math.pow(uu, 3)
        + 5.682633 * Math.pow(uu, 4) - 3.582633 * Math.pow(uu, 5);
    }
    var coeffs = new Array(n).fill(0);
    if (n === 3) {
      coeffs = [-0.7071, 0, 0.7071];
    } else if (n <= 5) {
      var an = c[n - 1] + polyA();
      var phi = (sumM2 - 2 * m[n - 1] * m[n - 1]) / (1 - 2 * an * an);
      var sq = Math.sqrt(phi);
      for (i = 0; i < n; i++) coeffs[i] = m[i] / sq;
      coeffs[n - 1] = an; coeffs[0] = -an;
    } else {
      var anA = c[n - 1] + polyA();
      var anB = c[n - 2] + polyB();
      var phi2 = (sumM2 - 2 * m[n - 1] * m[n - 1] - 2 * m[n - 2] * m[n - 2])
        / (1 - 2 * anA * anA - 2 * anB * anB);
      var sq2 = Math.sqrt(phi2);
      for (i = 0; i < n; i++) coeffs[i] = m[i] / sq2;
      coeffs[n - 1] = anA; coeffs[0] = -anA;
      coeffs[n - 2] = anB; coeffs[1] = -anB;
    }
    var bnum = 0;
    for (i = 0; i < n; i++) bnum += coeffs[i] * a[i];
    var W = (bnum * bnum) / ss;
    var p;
    if (n === 3) {
      p = (6 / Math.PI) * (Math.asin(Math.sqrt(Math.min(1, W))) - Math.asin(Math.sqrt(0.75)));
    } else if (n <= 11) {
      var gamma = -2.273 + 0.459 * n;
      var mu = 0.544 - 0.39978 * n + 0.025054 * n * n - 0.0006714 * n * n * n;
      var sig = Math.exp(1.3822 - 0.77857 * n + 0.062767 * n * n - 0.0020322 * n * n * n);
      var yv = -Math.log(gamma - Math.log(1 - W));
      p = 1 - normCdf((yv - mu) / sig);
    } else {
      var lnN = Math.log(n);
      var mu2 = -1.5861 - 0.31082 * lnN - 0.083751 * lnN * lnN + 0.0038915 * lnN * lnN * lnN;
      var sig2 = Math.exp(-0.4803 - 0.082676 * lnN + 0.0030302 * lnN * lnN);
      p = 1 - normCdf((Math.log(1 - W) - mu2) / sig2);
    }
    p = Math.min(1, Math.max(0, p));
    var st = { statistic: W, p: p, n: n };
    return { title: "Shapiro-Wilk 正規性検定", stat: st, display: [
      { caption: "検定結果（n=" + n + "）", headers: ["W統計量", "p値"], rows: [[W, p]] } ],
      notes: ["係数とp値は Royston の AS R94 近似によります（scipy.stats.shapiro と同じアルゴリズム系統）。"] };
  }

  /* ================= v3-D11. サンプルサイズ計算 ================= */
  function sampleSizeCalc(opts) {
    var type = opts.type || "meanEst";
    var alpha = opts.alpha || 0.05, power = opts.power || 0.8;
    var zA = normPpf(1 - alpha / 2), zB = normPpf(power);
    var rows = [], st = {}, note = "";
    if (type === "meanEst") {
      var sigma = opts.sigma, margin = opts.margin;
      if (!(sigma > 0 && margin > 0)) throw new Error("標準偏差 σ と許容誤差を入力してください");
      var n1 = Math.ceil(Math.pow(zA * sigma / margin, 2));
      st = { n: n1 };
      rows = [["母平均の推定（σ=" + sigma + "、許容誤差 " + margin + "）", n1]];
      note = "n = (z_{1-α/2} σ / E)² を切り上げています。";
    } else if (type === "propEst") {
      var pp = (opts.p === undefined || opts.p === null || isNaN(opts.p)) ? 0.5 : opts.p;
      var margin2 = opts.margin;
      if (!(margin2 > 0)) throw new Error("許容誤差を入力してください");
      var n2 = Math.ceil(zA * zA * pp * (1 - pp) / (margin2 * margin2));
      st = { n: n2 };
      rows = [["母比率の推定（p=" + pp + "、許容誤差 " + margin2 + "）", n2]];
      note = "n = z² p(1−p) / E² を切り上げています（p未指定時は最も保守的な 0.5）。";
    } else if (type === "meanTest1") {
      var d1 = opts.effect;
      if (!(d1 > 0)) throw new Error("効果量 d を入力してください");
      var n3 = Math.ceil(Math.pow((zA + zB) / d1, 2));
      st = { n: n3 };
      rows = [["1標本の平均の検定（効果量 d=" + d1 + "、検出力 " + power + "）", n3]];
      note = "正規近似（z検定ベース）による計算です。";
    } else if (type === "meanTest2") {
      var d2 = opts.effect;
      if (!(d2 > 0)) throw new Error("効果量 d を入力してください");
      var n4 = Math.ceil(2 * Math.pow((zA + zB) / d2, 2));
      st = { nPerGroup: n4, n: n4 };
      rows = [["2標本の平均の差の検定（効果量 d=" + d2 + "、検出力 " + power + "、1群あたり）", n4]];
      note = "正規近似による1群あたりの必要標本数です（statsmodels NormalIndPower.solve_power と同じ式）。";
    } else if (type === "corr") {
      var r = opts.effect;
      if (!(r > 0 && r < 1)) throw new Error("相関係数 r（0〜1）を入力してください");
      var zr = 0.5 * Math.log((1 + r) / (1 - r));
      var n5 = Math.ceil(Math.pow((zA + zB) / zr, 2)) + 3;
      st = { n: n5 };
      rows = [["相関の検定（r=" + r + "、検出力 " + power + "）", n5]];
      note = "Fisher の z 変換に基づく計算です。";
    } else {
      throw new Error("未対応の計算種別です");
    }
    st.type = type;
    return { title: "サンプルサイズ計算", stat: st, display: [
      { caption: "必要標本数（α=" + alpha + "）", headers: ["計算内容", "必要標本数"], rows: rows } ],
      notes: [note] };
  }

  /* ================= v3-D12. 傾向スコアマッチング ================= */
  function propensityMatching(treat, outcome, xCols, labels, caliperMult) {
    var tr = readBinary(treat, "処置変数");
    var yy = cleanNums(outcome), n = yy.length;
    if (tr.length !== n) throw new Error("件数が一致しません");
    var lr = logisticRegression(tr, xCols, labels);
    var probs = lr.stat.probs;
    if (!probs) throw new Error("傾向スコアを取得できませんでした");
    var logitPs = probs.map(function (p) {
      var pc = Math.min(1 - 1e-9, Math.max(1e-9, p));
      return Math.log(pc / (1 - pc));
    });
    var sdLogit = sd(logitPs);
    var mult = (caliperMult === undefined || caliperMult === null) ? 0.2 : caliperMult;
    var caliper = mult * sdLogit;
    var treatedIdx = [], controlIdx = [], i;
    for (i = 0; i < n; i++) (tr[i] === 1 ? treatedIdx : controlIdx).push(i);
    var usedControl = {};
    var pairs = [];
    treatedIdx.forEach(function (ti) {
      var best = -1, bestDist = Infinity;
      controlIdx.forEach(function (ci) {
        if (usedControl[ci]) return;
        var dist = Math.abs(logitPs[ti] - logitPs[ci]);
        if (dist < bestDist) { bestDist = dist; best = ci; }
      });
      if (best >= 0 && (mult === 0 || bestDist <= caliper)) {
        usedControl[best] = true;
        pairs.push([ti, best]);
      }
    });
    if (!pairs.length) throw new Error("マッチするペアがありませんでした（キャリパーを広げてください）");
    var att = mean(pairs.map(function (pr) { return yy[pr[0]] - yy[pr[1]]; }));
    function smd(idxsT, idxsC, col) {
      var vt = variance(idxsT.map(function (ii) { return col[ii]; }));
      var vc = variance(idxsC.map(function (ii) { return col[ii]; }));
      var mt = mean(idxsT.map(function (ii) { return col[ii]; }));
      var mc = mean(idxsC.map(function (ii) { return col[ii]; }));
      return (mt - mc) / Math.sqrt((vt + vc) / 2);
    }
    var matchedT = pairs.map(function (pr) { return pr[0]; });
    var matchedC = pairs.map(function (pr) { return pr[1]; });
    var allCols = xCols.map(cleanNums);
    var balanceRows = allCols.map(function (col, ci) {
      return [(labels && labels[ci]) || ("x" + (ci + 1)),
        smd(treatedIdx, controlIdx, col), smd(matchedT, matchedC, col)];
    });
    balanceRows.push(["傾向スコア", smd(treatedIdx, controlIdx, probs), smd(matchedT, matchedC, probs)]);
    var st = { att: att, nPairs: pairs.length, nTreated: treatedIdx.length,
      nControl: controlIdx.length, caliper: caliper, probs: probs,
      smdBefore: balanceRows.map(function (r) { return r[1]; }),
      smdAfter: balanceRows.map(function (r) { return r[2]; }) };
    return { title: "傾向スコアマッチング", stat: st, display: [
      { caption: "マッチング結果（最近傍1:1、キャリパー = " + mult + " × SD(logit PS) = " + caliper.toPrecision(3) + "）",
        headers: ["項目", "値"], rows: [
          ["マッチしたペア数", pairs.length], ["処置群", treatedIdx.length], ["対照群", controlIdx.length],
          ["ATT（処置群平均処置効果）", att] ] },
      { caption: "バランス（標準化平均差 SMD）", headers: ["変数", "マッチ前", "マッチ後"], rows: balanceRows } ],
      notes: ["傾向スコアは二項ロジスティック回帰で推定し、処置群の順に最も近い未使用の対照と1:1でマッチングしています（非復元）。キャリパー0で無制限です。SMD の絶対値0.1以下がバランスの目安です。"] };
  }


  /* ================= 公開 API ================= */
  var StatsLib = {
    // 特殊関数・分布
    gammaln: gammaln, gammaP: gammaP, gammaQ: gammaQ, betainc: betainc,
    normPdf: normPdf, normCdf: normCdf, normPpf: normPpf,
    tCdf: tCdf, tPpf: tPpf, chi2Cdf: chi2Cdf, chi2Ppf: chi2Ppf,
    fCdf: fCdf, fPpf: fPpf,
    studentizedRangeCdf: studentizedRangeCdf, studentizedRangePpf: studentizedRangePpf,
    // 基本ユーティリティ
    cleanNums: cleanNums, mean: mean, variance: variance, sd: sd,
    quantile: quantile, ranks: ranks,
    // 手法
    describe: describe, frequency: frequency, grubbs: grubbs, jarqueBera: jarqueBera,
    correlationMatrix: correlationMatrix, partialCorrelationMatrix: partialCorrelationMatrix,
    spearmanMatrix: spearmanMatrix,
    meanCI: meanCI, tTestOneSample: tTestOneSample, tTestTwoSample: tTestTwoSample,
    tTestPaired: tTestPaired, fTestVariances: fTestVariances,
    mannWhitney: mannWhitney, wilcoxonSignedRank: wilcoxonSignedRank, signTest: signTest,
    chiSquareGOF: chiSquareGOF, chiSquareIndependence: chiSquareIndependence,
    fisherExact: fisherExact,
    anovaOneWay: anovaOneWay, anovaTwoWayNoRep: anovaTwoWayNoRep,
    anovaTwoWayRep: anovaTwoWayRep, tukeyHSD: tukeyHSD,
    regression: regression, xbarR: xbarR,
    jacobiEigen: jacobiEigen, pca: pca, hierarchicalCluster: hierarchicalCluster,
    logisticRegression: logisticRegression,
    // v3
    xbarS: xbarS, pChart: pChart, npChart: npChart, cChart: cChart, uChart: uChart,
    varianceCI: varianceCI, varianceTest: varianceTest,
    proportionCI: proportionCI, proportionTest: proportionTest, proportionDiff: proportionDiff,
    kendallMatrix: kendallMatrix,
    kruskalWallis: kruskalWallis, friedmanTest: friedmanTest, cochranQ: cochranQ,
    jonckheereTerpstra: jonckheereTerpstra, medianTest: medianTest,
    brunnerMunzel: brunnerMunzel, ksTwoSample: ksTwoSample,
    residualAnalysis: residualAnalysis, riskOdds: riskOdds, cochranArmitage: cochranArmitage,
    mantelHaenszel: mantelHaenszel, mcnemarTest: mcnemarTest, cohenKappa: cohenKappa,
    factorAnalysis: factorAnalysis, ldaAnalysis: ldaAnalysis,
    multinomialLogit: multinomialLogit, orderedLogit: orderedLogit,
    canonicalCorrelation: canonicalCorrelation, quantification1: quantification1,
    mixedModel: mixedModel, classicalMDS: classicalMDS,
    kaplanMeier: kaplanMeier, logrankTest: logrankTest, coxRegression: coxRegression,
    movingAverage: movingAverage, expSmoothing: expSmoothing, acfPacf: acfPacf,
    adfTest: adfTest, curveFit: curveFit, rocCurve: rocCurve,
    orthogonalArray: orthogonalArray, shapiroWilk: shapiroWilk,
    sampleSizeCalc: sampleSizeCalc, propensityMatching: propensityMatching,
    solveOLS: solveOLS, chiSquareCalc: chiSquareCalc, bfgsMinimize: bfgsMinimize, numericHessian: numericHessian
  };

  if (typeof module !== "undefined" && module.exports) module.exports = StatsLib;
  global.StatsLib = StatsLib;
})(typeof window !== "undefined" ? window : globalThis);
