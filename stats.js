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
    return {
      title: k === 1 ? "単回帰分析" : "重回帰分析", stat: st,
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
        "標準化は不偏標準偏差（分母 n−1）で行います。"]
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
      pseudoR2: pseudoR2, aic: aic, accuracy: accuracy,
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
      notes: ["管理限界の係数: A2=" + cst[0] + ", D3=" + cst[1] + ", D4=" + cst[2]]
    };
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
    logisticRegression: logisticRegression
  };

  if (typeof module !== "undefined" && module.exports) module.exports = StatsLib;
  global.StatsLib = StatsLib;
})(typeof window !== "undefined" ? window : globalThis);
