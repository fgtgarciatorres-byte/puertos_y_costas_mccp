/* Motor de cálculo: clima marítimo, propagación, dique en talud y dique de cajones.
   Funciones puras, sin DOM. Unidades: m, s, t y kN (se indica en cada función).
   Cada cálculo devuelve `p`: pasos [concepto, fórmula, sustitución, resultado]. */
const g = 9.81, PI = Math.PI, rad = a => a * PI / 180;
const f = (x, d = 2) => !isFinite(x) ? '—' : x.toLocaleString('es-ES', { minimumFractionDigits: d, maximumFractionDigits: d, useGrouping: Math.abs(x) >= 10000 });
const fe = x => !isFinite(x) ? '—' : x === 0 ? '0' : Math.abs(x) >= 0.01 && Math.abs(x) < 1e4 ? f(x, Math.abs(x) < 1 ? 3 : 2) : x.toExponential(1).replace('.', ',').replace('e', '·10^').replace('+', '');
const interp = (X, Y, x) => { if (x <= X[0]) return Y[0]; for (let i = 1; i < X.length; i++) if (x <= X[i]) return Y[i - 1] + (Y[i] - Y[i - 1]) * (x - X[i - 1]) / (X[i] - X[i - 1]); return Y[Y.length - 1]; };

/* ---------- Teoría lineal ---------- */
const L0 = T => g * T * T / (2 * PI);
function onda(T, d) {
  const l0 = L0(T); let k = 2 * PI / l0 / Math.sqrt(Math.tanh(2 * PI * d / l0));
  for (let i = 0; i < 60; i++) { const th = Math.tanh(k * d), F = g * k * th - (2 * PI / T) ** 2, dF = g * th + g * k * d * (1 - th * th), n = k - F / dF; if (Math.abs(n - k) < 1e-12) { k = n; break; } k = n; }
  const L = 2 * PI / k, c = L / T, kd2 = 2 * k * d, n = kd2 > 600 ? .5 : .5 * (1 + kd2 / Math.sinh(kd2)), cg0 = l0 / T / 2;
  return { L, l0, c, c0: l0 / T, n, cg: n * c, Ks: Math.sqrt(cg0 / (n * c)) };
}
function snell(T, d, th0) { const o = onda(T, d), s = Math.sin(rad(th0)) * o.c / o.c0, th = Math.asin(s) * 180 / PI; return { th, Kr: Math.sqrt(Math.cos(rad(th0)) / Math.cos(rad(th))) }; }

/* ---------- Régimen extremal ---------- */
const lgam = z => { const c = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, .001208650973866179, -5.395239384953e-6]; let y = z, t = z + 5.5; t -= (z + .5) * Math.log(t); let s = 1.000000000190015; for (const q of c) s += q / ++y; return -t + Math.log(2.5066282746310005 * s / z); };
function rng(s) { return () => { s |= 0; s = s + 0x6D2B79F5 | 0; let t = Math.imul(s ^ s >>> 15, 1 | s); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
/* Weibull biparamétrica de los excesos y = Hs − α por máxima verosimilitud */
function weibullMV(y) {
  const v = y.filter(x => x > 1e-6), n = v.length, ln = v.map(Math.log), ml = ln.reduce((a, b) => a + b, 0) / n;
  const h = c => { let A = 0, B = 0; for (let i = 0; i < n; i++) { const p = Math.exp(c * ln[i]); A += p * ln[i]; B += p; } return A / B - 1 / c - ml; };
  let a = .15, b = 12; for (let i = 0; i < 60; i++) { const m = (a + b) / 2; h(m) > 0 ? b = m : a = m; }
  const c = (a + b) / 2; let s = 0; for (const x of v) s += x ** c; return { gam: c, bet: (s / n) ** (1 / c) };
}
const Fw = (H, r) => H <= r.alf ? 0 : 1 - Math.exp(-(((H - r.alf) / r.bet) ** r.gam));
const Pa = (H, r) => 1 - Math.exp(-r.lam * (1 - Fw(H, r)));
/* Inversa exacta de Tr = 1/Pa con Pa = 1 − exp(−λ(1−Fw)) */
function Hret(Tr, r) { const q = -Math.log(1 - 1 / Tr) / r.lam; return q >= 1 ? r.alf : r.alf + r.bet * (-Math.log(q)) ** (1 / r.gam); }
/* Banda del 90 %: remuestreo paramétrico (percentiles 5 y 95) */
function banda(r, Trs, N = 300) {
  const R = rng(20261), n0 = Math.max(8, Math.round(r.lam * r.anos)), res = Trs.map(() => []);
  for (let b = 0; b < N; b++) {
    let z = 0; for (let i = 0; i < 12; i++) z += R(); z -= 6; const n = Math.max(6, Math.round(n0 + z * Math.sqrt(n0))), y = [];
    for (let i = 0; i < n; i++) y.push(r.bet * (-Math.log(1 - R() * .9999999)) ** (1 / r.gam));
    const w = weibullMV(y), q = { ...r, ...w, lam: n / r.anos }; Trs.forEach((T, i) => res[i].push(Hret(T, q)));
  }
  return res.map(a => { a.sort((x, y) => x - y); return [a[Math.floor(.05 * N)], a[Math.floor(.95 * N)]]; });
}
/* Selección de temporales (POT) con independencia de `dias` entre picos */
function pot(t, h, ok, u, dias) {
  const gap = dias * 864e5, P = []; let cur = null;
  for (let i = 0; i < h.length; i++) { if (!(h[i] > u) || !ok(i)) continue; if (cur && t[i] - cur.t < gap) { if (h[i] > cur.h) cur = P[P.length - 1] = { t: t[i], h: h[i], i }; } else { cur = { t: t[i], h: h[i], i }; P.push(cur); } }
  return P;
}
function ajusteTp(pares) { // Tp = a·Hs^c por mínimos cuadrados en logaritmos
  const v = pares.filter(p => p[0] > 0 && p[1] > 0); if (v.length < 5) return null;
  let x = 0, y = 0, xx = 0, xy = 0; for (const [a, b] of v) { const X = Math.log(a), Y = Math.log(b); x += X; y += Y; xx += X * X; xy += X * Y; }
  const n = v.length, c = (n * xy - x * y) / (n * xx - x * x); return { a: Math.exp((y - c * x) / n), c };
}
function regMedio(h) { // Weibull de mínimos del régimen medio, papel probabilístico (parte central y alta)
  const s = Float64Array.from(h).sort(), n = s.length, q = p => s[Math.min(n - 1, Math.floor(p * n))]; let best = null;
  const ps = []; for (let p = .1; p < .995; p += .015) ps.push(p); ps.push(.995, .998);
  for (let A = 0; A <= q(.05); A += .02) { let x = 0, y = 0, xx = 0, xy = 0, yy = 0, m = 0; for (const p of ps) { const H = q(p) - A; if (H <= 0) continue; const X = Math.log(H), Y = Math.log(-Math.log(1 - p)); x += X; y += Y; xx += X * X; xy += X * Y; yy += Y * Y; m++; } const C = (m * xy - x * y) / (m * xx - x * x), r2 = (m * xy - x * y) ** 2 / ((m * xx - x * x) * (m * yy - y * y)), B = Math.exp((x - y / C) / m); if (!best || r2 > best.r2) best = { A, B, C, r2 }; }
  return { ...best, q, H12: q(1 - 12 / 8766), med: q(.5), n };
}
/* ROM 0.0-01: vida útil y probabilidad conjunta */
function rom(ire, isa, V, reparto) {
  const Vmin = ire <= 5 ? 15 : ire <= 20 ? 25 : 50, r = ire <= 5 ? 'r1' : ire <= 20 ? 'r2' : 'r3';
  const [s, pu] = isa < 5 ? ['s1', .2] : isa < 20 ? ['s2', .1] : isa < 30 ? ['s3', .01] : ['s4', .0001];
  const vida = Math.max(V || 0, Vmin), pm = pu * reparto; return { Vmin, r, s, pu, vida, pm, Tr: 1 / (1 - (1 - pm) ** (1 / vida)) };
}

/* ---------- REET por máximos anuales (método de clase: Gumbel y Weibull–Goda) ---------- */
const FDD = [{ k: 'g', n: 'Gumbel', C: 0, a1: .64, a2: 9, c: 0 }, { k: '2', n: 'Weibull C=2', C: 2, a1: 2.24, a2: 11.4, c: .5 }, { k: '1.4', n: 'Weibull C=1,4', C: 1.4, a1: 2.05, a2: 11.4, c: .4 }, { k: '1', n: 'Weibull C=1', C: 1, a1: 1.92, a2: 11.4, c: .3 }, { k: '0.75', n: 'Weibull C=0,75', C: .75, a1: 1.65, a2: 11.4, c: 0 }];
const yTr = (C, T) => C ? Math.log(T) ** (1 / C) : -Math.log(-Math.log(1 - 1 / T));
function ajustaFDD(H) { // recta Hs = A + B·y con las posiciones de dibujo de clase
  const h = [...H].sort((a, b) => b - a), N = h.length, m = h.reduce((a, b) => a + b) / N, sd = Math.sqrt(h.reduce((a, b) => a + (b - m) ** 2, 0) / (N - 1));
  return { N, m, sd, l: FDD.map(d => { const Y = h.map((_, i) => { const F = d.C ? 1 - (i + 1 - .2 - .27 / Math.sqrt(d.C)) / (N + .2 + .23 / Math.sqrt(d.C)) : 1 - (i + 1) / (N + 1); return d.C ? (-Math.log(1 - F)) ** (1 / d.C) : -Math.log(-Math.log(F)); }), my = Y.reduce((a, b) => a + b) / N; let xy = 0, xx = 0, yy = 0; h.forEach((v, i) => { xy += (Y[i] - my) * (v - m); xx += (Y[i] - my) ** 2; yy += (v - m) ** 2; }); const B = xy / xx; return { k: d.k, A: m - B * my, B, R2: xy * xy / xx / yy }; }) };
}
/* Hs y semibanda del 90 % (Goda, 1988) con λ = ν = 1 */
function hsFDD(q, sd, N, T) { const d = FDD.find(x => x.k === q.k), y = yTr(d.C, T), a = d.a1 * Math.exp(d.a2 * N ** -1.3), s = Math.sqrt((1 + a * (y - d.c) ** 2) / N) * sd; return { y, H: q.A + q.B * y, s, d: 1.65 * s }; }
const enArco = (d, a, b) => { const x = ((d % 360) + 360) % 360; return a <= b ? x >= a && x <= b : x >= a || x <= b; };
function maxAnuales(S, a, b, cobMin) { // un máximo por año dentro del sector; descarta años con poca cobertura
  const Y = new Map(); let y = 0, y1 = -Infinity, o = null; const porAno = 8766 / S.paso;
  for (let i = 0; i < S.n; i++) { if (S.t[i] >= y1) { y = new Date(S.t[i]).getUTCFullYear(); y1 = Date.UTC(y + 1, 0, 1); o = Y.get(y) || { y, n: 0, h: 0, i: -1 }; Y.set(y, o); } if (S.hs[i] !== S.hs[i]) continue; o.n++; if (S.hs[i] > o.h && (a === null || (S.dir[i] === S.dir[i] && enArco(S.dir[i], a, b)))) { o.h = S.hs[i]; o.i = i; } }
  const l = [...Y.values()].filter(o => o.i >= 0); return { ok: l.filter(o => o.n / porAno >= cobMin), no: l.filter(o => o.n / porAno < cobMin).map(o => o.y) };
}
/* Coeficientes direccionales de clase, de N en sentido horario; null: no figura en la memoria */
const RUMBOS = ['N', 'NNE', 'NE', 'ENE', 'E', 'ESE', 'SE', 'SSE', 'S', 'SSO', 'SO', 'OSO', 'O', 'ONO', 'NO', 'NNO'];
const CD = [.802, .758, .640, .527, .417, .401, .417, .343, .345, null, null, null, null, null, null, .945];
/* Régimen medio y rosa a partir de la serie */
const PS = [.01, .05, .1, .2, .3, .4, .5, .6, .7, .8, .9, .95, .98, .99, .995, .999, .9999, 1];
function resumen(S) {
  const cl = [0, 1, 2, 3, 4, 99], fr = RUMBOS.map(() => [0, 0, 0, 0, 0]), su = RUMBOS.map(() => 0), mx = RUMBOS.map(() => 0), v = []; let n = 0;
  for (let i = 0; i < S.n; i++) { const x = S.hs[i]; if (x !== x) continue; v.push(x); const d = S.dir[i]; if (d !== d) continue; n++; const k = Math.round((d % 360) / 22.5) % 16; let j = 0; while (x >= cl[j + 1]) j++; fr[k][j]++; su[k] += x; if (x > mx[k]) mx[k] = x; }
  const M = regMedio(v); return { fr: n ? fr.map(a => a.map(x => x / n)) : null, tb: n ? fr.map((a, k) => { const m = a.reduce((x, y) => x + y); return { f: m / n, me: m ? su[k] / m : 0, mx: mx[k] }; }) : null, q: PS.map(p => M.q(p)), A: M.A, B: M.B, C: M.C, med: M.med, H12: M.H12 };
}
/* Gama de Tp: las tres clases de 1 s con más máximos mensuales del sector en cada rumbo */
function gamaTp(S, a, b) {
  const mes = new Map(); let k = '', t1 = -Infinity; for (let i = 0; i < S.n; i++) { if (S.t[i] >= t1) { const D = new Date(S.t[i]); k = D.getUTCFullYear() * 12 + D.getUTCMonth(); t1 = Date.UTC(D.getUTCFullYear(), D.getUTCMonth() + 1, 1); } if (S.hs[i] === S.hs[i] && S.tp[i] > 0 && S.dir[i] === S.dir[i] && enArco(S.dir[i], a, b)) { const m = mes.get(k); if (m === undefined || S.hs[i] > S.hs[m]) mes.set(k, i); } }
  const T = {}, G = {}, num = {}; for (const i of mes.values()) { const r = RUMBOS[Math.round((S.dir[i] % 360) / 22.5) % 16], c = Math.round(S.tp[i]); num[r] = (num[r] || 0) + 1; (T[r] ??= {})[c] = (T[r][c] || 0) + 1; G[c] = (G[c] || 0) + 1; }
  const tres = o => Object.entries(o).sort((x, y) => y[1] - x[1]).slice(0, 3).map(x => +x[0]).sort((x, y) => x - y), gama = {}; for (const r in T) if (num[r] >= 10 && Object.keys(T[r]).length >= 3) gama[r] = tres(T[r]); return { gama, gl: tres(G), num };
}

/* ---------- Rotura: ábacos del SPM ---------- */
const X73 = [.0004, .0006, .001, .002, .004, .006, .01, .015].map(Math.log), M73 = [.02, .033, .05, .1];
const Y73 = [[2.09, 1.87, 1.61, 1.335, 1.14, 1.055, .972, .94], [2.28, 2.015, 1.74, 1.435, 1.225, 1.13, 1.035, .98], [2.42, 2.14, 1.84, 1.55, 1.285, 1.18, 1.062, 1.005], [2.53, 2.265, 1.97, 1.62, 1.365, 1.24, 1.108, 1.035]];
const fig73 = (H, T, m) => { const x = Math.log(H / (g * T * T)); return interp(M73, Y73.map(y => interp(X73, y, x)), m); }; // Hb/H0'
const wegB = (Hb, T, m) => { const a = 43.75 * (1 - Math.exp(-19 * m)), b = 1.56 / (1 + Math.exp(-19.5 * m)); return 1 / Math.max(.2, b - a * Hb / (g * T * T)); }; // dbmin/Hb
const wegA = (Hb, T) => interp([0, .005, .01, .014, .0172], [1.47, 1.515, 1.57, 1.64, 1.74], Hb / (g * T * T)); // dbmax/Hb
function hbSPM(ds, T, m) { const tau = Math.max(0, 4 - 9.25 * m); let H = ds; for (let i = 0; i < 200; i++) H = .5 * H + .5 * ds / Math.max(.2, wegB(H, T, m) - m * tau); return H; } // fig. 7-4
function hbGoda(ds, T, m, A = .17) { const l = L0(T); let H = ds; for (let i = 0; i < 200; i++) H = .5 * H + .5 * A * l * (1 - Math.exp(-1.5 * PI * (ds + 5 * m * H) / l * (1 + 15 * m ** (4 / 3)))); return H; }
function h0equiv(Hb, T, m) { let a = .05, b = 40; for (let i = 0; i < 60; i++) { const c = (a + b) / 2; c * fig73(c, T, m) > Hb ? b = c : a = c; } return (a + b) / 2; } // fig. 7-5
/* Tabla de propagación del enunciado del trabajo (isóbatas −1…−112) */
const TAB = { iso: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 28, 32, 35, 39, 42, 46, 49, 53, 56, 60, 63, 67, 70, 74, 77, 81, 84, 88, 91, 95, 98, 102, 105, 109, 112],
  d: [4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 31, 35, 38, 42, 45, 49, 52, 56, 59, 63, 66, 70, 73, 77, 80, 84, 87, 91, 94, 98, 101, 105, 108, 112, 115],
  Ks: [1.258, 1.198, 1.153, 1.117, 1.088, 1.064, 1.044, 1.027, 1.012, .999, .988, .978, .969, .961, .955, .949, .943, .939, .935, .931, .928, .925, .923, .920, .919, .915, .913, .914, .915, .919, .923, .927, .932, .937, .942, .948, .953, .957, .962, .966, .970, .974, .977, .980, .982, .985, .987, .989, .990, .992],
  Kr: [.650, .655, .664, .675, .691, .712, .732, .751, .768, .783, .797, .811, .824, .839, .853, .868, .883, .900, .916, .932, .947, .957, .963, .967, .970, .975, .980, .983, .986, .988, .990, .991, .992, .993, .994, .995, .996, .997, .997, .998, .998, .998, .999, .999, .999, .999, .999, .999, 1, 1],
  az: [97.1, 94.7, 92, 89.1, 86.1, 82.8, 79.8, 77.2, 74.8, 72.7, 70.8, 69, 67.2, 65.6, 63.9, 62.3, 60.8, 59.3, 57.8, 56.5, 55.1, 54.1, 53.4, 52.7, 52.3, 51.1, 50, 49.2, 48.5, 48, 47.5, 47.2, 46.9, 46.6, 46.3, 46.1, 46, 45.8, 45.7, 45.6, 45.5, 45.4, 45.3, 45.3, 45.2, 45.2, 45.2, 45.1, 45.1, 45.1] };
/* coeficientes en una profundidad d (incluida la marea) */
function coef(c, d) {
  const iso = Math.max(0, d - c.marea);
  if (c.metodo === 'tabla') return { Ks: interp(TAB.d, TAB.Ks, d), Kr: interp(TAB.iso, TAB.Kr, iso), iso };
  const Ks = onda(c.T, d).Ks;
  if (c.metodo === 'snell') return { Ks, Kr: snell(c.T, d, Math.min(85, Math.abs(c.th0))).Kr, iso };
  return { Ks, Kr: c.KrM, iso };
}
/* Método Ro/SRD: c = {H0,T,m,marea,iso(pie),metodo,th0,KrM,Kd} */
function rotura(c) {
  const ds = c.iso + c.marea, T = c.T, Kd = c.Kd, p = [], k = coef(c, ds), Hnr = c.H0 * k.Ks * k.Kr * Kd;
  const HbM = hbSPM(ds, T, c.m), H0M = h0equiv(HbM, T, c.m), Hg = hbGoda(ds, T, c.m);
  const paso = H => { const Hb = H * fig73(H, T, c.m); return { H, Hb, dmin: Hb * wegB(Hb, T, c.m), dmax: Hb * wegA(Hb, T) }; };
  const itera = Ho => { const it = [paso(Ho)]; for (let i = 0; i < 25; i++) { const q = it[it.length - 1], kk = coef(c, q.dmax), H = Ho * kk.Ks * kk.Kr * Kd, n = { ...paso(H), Kr: kk.Kr, Ks: kk.Ks }; it.push(n); if (Math.abs(H - q.H) < .015 * q.H) break; } return it; };
  const sit = q => ds > q.dmax ? 'no' : ds >= q.dmin ? 'rotura' : 'rota';
  // Paso 1: si el temporal supera la H0 capaz de romper en el pie, se parte de esa H0
  const Ho1 = Math.min(c.H0, H0M), series = []; let Ho = c.H0, r = itera(Ho), s = sit(r[r.length - 1]); series.push({ Ho, it: r, s });
  const s0 = s; let HoR = null;
  if (s === 'rota') for (Ho = c.H0 - (c.dH || .25); Ho > .4; Ho -= (c.dH || .25)) { const q = itera(Ho), z = sit(q[q.length - 1]); series.push({ Ho, it: q, s: z }); if (z !== 'rota') { if (z === 'rotura') { r = q; s = z; HoR = Ho; } break; } }
  const u = r[r.length - 1]; let H, tipo;
  if (s0 === 'no') { H = Hnr; tipo = 'no'; } else if (s === 'rotura') { H = Math.min(u.Hb, HbM); tipo = 'rotura'; } else { H = Math.min(Hnr, HbM); tipo = 'rota'; }
  const o = onda(T, ds);
  p.push(['Profundidad al pie', 'ds = isóbata + marea', `${f(c.iso)} + ${f(c.marea)}`, f(ds) + ' m']);
  p.push(['Altura en no rotura', 'Hs,po = H0·Kr·Ks·Kd', `${f(c.H0)}·${f(k.Kr, 3)}·${f(k.Ks, 3)}·${f(Kd)}`, f(Hnr) + ' m']);
  p.push(['Hb máxima geométrica (SPM 7-4)', 'Hb = ds/(β − m·τp), τp = 4 − 9,25m', `${f(ds)}/(${f(wegB(HbM, T, c.m), 3)} − ${f(c.m, 4)}·${f(Math.max(0, 4 - 9.25 * c.m), 2)})`, f(HbM) + ' m']);
  p.push(['Contraste Goda (1974)', 'Hb = 0,17·L0·[1 − e^(−1,5π·db/L0·(1+15m^4/3))]', `L0 = ${f(o.l0, 1)} m; db = ds + 5m·Hb = ${f(ds + 5 * c.m * Hg)} m`, f(Hg) + ' m']);
  p.push(["H0′ capaz de generarla (SPM 7-5)", "H0′ = Hb/(Hb/H0′)", `${f(HbM)}/${f(HbM / H0M, 3)}`, f(H0M) + ' m']);
  p.push(['Comparación con el temporal', H0M > c.H0 ? "H0′ > Hs,ext → se itera con Hs,ext" : "H0′ < Hs,ext → la ola extrema rompe antes; se buscan olas menores", `${f(H0M)} frente a ${f(c.H0)}`, H0M > c.H0 ? 'caso B' : 'caso A']);
  if (HoR) p.push(['Tanteo de olas menores', 'H0 = Hs,ext − n·ΔH hasta que el pie quede dentro del IR', `ΔH = ${f(c.dH || .25)} m`, 'H0 = ' + f(HoR) + ' m']);
  r.forEach((q, i) => p.push([`Iteración ${i}`, i ? 'Hᵢ = H0·Kr·Ks·Kd en dbmax anterior' : 'Hb = H0·(Hb/H0′) [7-3]; IR [7-2]', i ? `${f(r[0].H)}·${f(q.Kr, 3)}·${f(q.Ks, 3)}·${f(Kd)} = ${f(q.H)} m → Hb = ${f(q.Hb)} m` : `H = ${f(q.H)} m → Hb = ${f(q.Hb)} m`, `IR ${f(q.dmin)}–${f(q.dmax)} m`]));
  p.push(['Posición del pie del talud', 'ds > dbmax: no rotura · dentro: rotura · ds < dbmin: ola rota', `ds = ${f(ds)}; IR = ${f(u.dmin)}–${f(u.dmax)}`, { no: 'NO ROTURA', rotura: 'ROTURA', rota: 'OLA ROTA' }[tipo]]);
  return { i: c, ds, Hnr, k, HbM, H0M, Hg, series, it: r, IR: [u.dmin, u.dmax], ir0: series[0].it[series[0].it.length - 1], s0, HoR, H, tipo, o, p, Ho1 };
}
/* Goda: Hs y Hmáx dentro de la zona de rompientes (apuntes, Tema 4-II) */
function godaSurf(H0p, T, h, m, Ks) {
  const l = L0(T), s = H0p / l, b0 = .028 * s ** -.38 * Math.exp(20 * m ** 1.5), b1 = .52 * Math.exp(4.2 * m), bm = Math.max(.92, .32 * s ** -.29 * Math.exp(2.4 * m)), c0 = .052 * s ** -.38 * Math.exp(20 * m ** 1.5), c1 = .63 * Math.exp(3.8 * m), cm = Math.max(1.65, .53 * s ** -.29 * Math.exp(2.4 * m));
  if (h / l >= .2) return { Hs: Ks * H0p, Hmax: 1.8 * Ks * H0p, prof: true };
  return { Hs: Math.min(b0 * H0p + b1 * h, bm * H0p, Ks * H0p), Hmax: Math.min(c0 * H0p + c1 * h, cm * H0p, 1.8 * Ks * H0p), prof: false };
}

/* ---------- Dique en talud ---------- */
const PIEZAS = {
  esc: { n: 'Escollera', f: 2.38, k: 1, capas: 2, gam: 2.6, gr: .55, por: 37, run: [1.37, -.6, -.85, -.43], cc: 3.64 },
  blo: { n: 'Bloque cúbico', f: 2.84, k: 1.1, capas: 2, gam: 2.4, gr: .5, por: 47, run: [1.05, -.67, -.72, -.42], cc: 2.8 },
  tet: { n: 'Tetrápodo', f: 3.44, k: 1.04, capas: 2, gam: 2.4, gr: .5, por: 50, run: [.93, -.75, -.8, -.45], cc: 1.77 },
  acr: { n: 'Acrópodo', f: 3.44, k: 1.3, capas: 1, gam: 2.4, gr: .5, por: 52, run: [.93, -.75, -.8, -.45], cc: 1.77 },
  dol: { n: 'Dolo', f: 3.44, k: .94, capas: 2, gam: 2.4, gr: .5, por: 56, run: [.7, -.82, -.75, -.49], cc: 1.77 } };
/* N de Iribarren, inicio de avería: [hacia abajo, hacia arriba] */
const NIR = { tn: { esc: [.43, .849], blo: [.43, .918], tet: [.656, 1.743] }, to: { esc: [.438, 1.515], blo: [.452, 1.474], tet: [1.014, 3.572] }, m: { esc: [.386, 2.184], blo: [.468, 2.171], tet: [1.128, 4.65] } };
const ct = (a, b, c, x) => interp([1.5, 2, 3], [a, b, c], x);
function KD(pz, morro, rompe, cot) {
  if (!morro) return { esc: [2, 4], blo: [5.5, 6], tet: [7, 8], acr: [10, 12], dol: [15.8, 31.8] }[pz][rompe ? 0 : 1];
  return { esc: rompe ? ct(1.9, 1.6, 1.3, cot) : ct(3.2, 2.8, 2.3, cot), blo: rompe ? 4 : 5, tet: rompe ? ct(5, 4.5, 3.5, cot) : ct(6, 5.5, 4, cot), acr: rompe ? 10 / 1.5 : 8, dol: rompe ? ct(8, 8, 7, cot) : ct(16, 16, 14, cot) }[pz];
}
/* q = {H, tipo, Tm, Tp, pz, cot, gam, gw, morro, obl, may, S, Nod, N, P, KDm} */
function manto(q) {
  const P = PIEZAS[q.pz], a = Math.atan(1 / q.cot), d = q.gam / q.gw, D = d - 1, R = q.gam / D ** 3, may = q.tipo === 'no' ? q.may : 1, A = may * q.H, fam = q.pz === 'esc' || q.pz === 'blo' ? q.pz : 'tet', out = [];
  // Iribarren
  const [Nb, Nr] = NIR[q.morro ? 'm' : q.obl ? 'to' : 'tn'][fam], qb = Nb / (P.f * Math.cos(a) - Math.sin(a)) ** 3, qr = Nr / (P.f * Math.cos(a) + Math.sin(a)) ** 3, Wi = Math.max(qb, qr) * R * A ** 3;
  out.push({ n: 'Iribarren', W: Wi, p: [
    ['Altura de cálculo', q.tipo === 'no' ? 'A = c·Hs' : 'A = Hb (rotura: sin mayorar)', q.tipo === 'no' ? `${f(may)}·${f(q.H)}` : f(q.H), f(A) + ' m'],
    ['R (pesos específicos)', 'R = γ/(γ/γw − 1)³', `${f(q.gam)}/(${f(q.gam)}/${f(q.gw, 3)} − 1)³`, f(R, 3)],
    ['Q equilibrio hacia abajo', 'N/(f·cosα − senα)³', `${f(Nb, 3)}/(${f(P.f)}·${f(Math.cos(a), 3)} − ${f(Math.sin(a), 3)})³`, f(qb, 4)],
    ['Q equilibrio hacia arriba', 'N/(f·cosα + senα)³', `${f(Nr, 3)}/(${f(P.f)}·${f(Math.cos(a), 3)} + ${f(Math.sin(a), 3)})³`, f(qr, 4)],
    ['Peso', 'P = máx(Q)·R·A³', `${f(Math.max(qb, qr), 4)}·${f(R, 3)}·${f(A)}³`, f(Wi) + ' t']] });
  // Hudson
  const K = q.KDm > 0 ? q.KDm : KD(q.pz, q.morro, q.tipo !== 'no', q.cot), Wh = R * A ** 3 / (K * q.cot);
  out.push({ n: 'Hudson', W: Wh, K, p: [['Coeficiente de estabilidad', q.KDm > 0 ? 'KD introducido' : `tabla SPM, ${q.morro ? 'morro' : 'tronco'}, ola ${q.tipo !== 'no' ? 'rompiente' : 'no rompiente'}`, '', f(K, 1)], ['Peso', 'P = γ·A³/(KD·Δ³·cotα)', `${f(q.gam)}·${f(A)}³/(${f(K, 1)}·${f(D, 3)}³·${f(q.cot)})`, f(Wh) + ' t']] });
  // Van der Meer
  const s = 2 * PI * q.H / (g * q.Tm ** 2), xi = Math.tan(a) / Math.sqrt(s), N = Math.min(7500, q.N); let Ns, pp, nom, av = '';
  if (q.pz === 'esc') {
    const xc = (6.2 * q.P ** .31 * Math.sqrt(Math.tan(a))) ** (1 / (q.P + .5)), pl = xi < xc, e = (q.S / Math.sqrt(N)) ** .2;
    Ns = pl ? 6.2 * q.P ** .18 * e / Math.sqrt(xi) : q.P ** -.13 * Math.sqrt(q.cot) * e * xi ** q.P; nom = 'Van der Meer (escollera)';
    pp = [['Iribarren crítico', 'ξc = (6,2·P^0,31·√tanα)^(1/(P+0,5))', `P = ${f(q.P, 1)}`, f(xc)], ['Tipo de rotura', 'ξ < ξc: plunging', `${f(xi)} frente a ${f(xc)}`, pl ? 'plunging' : 'surging'], ['Número de estabilidad', pl ? 'Ns = 6,2·P^0,18·(S/√N)^0,2·ξ^−0,5' : 'Ns = 1,0·P^−0,13·(S/√N)^0,2·√cotα·ξ^P', `S = ${f(q.S, 1)}; N = ${N}`, f(Ns, 3)]];
  } else if (q.pz === 'blo') { Ns = (6.7 * q.Nod ** .4 / N ** .3 + 1) * s ** -.1; nom = 'Van der Meer (cubos)'; pp = [['Número de estabilidad', 'Ns = (6,7·Nod^0,4/N^0,3 + 1)·som^−0,1', `Nod = ${f(q.Nod)}; N = ${N}`, f(Ns, 3)]]; if (Math.abs(q.cot - 1.5) > .01) av = 'Ensayada solo con cot α = 1,5.'; }
  else if (q.pz === 'tet') { Ns = (3.75 * q.Nod ** .5 / N ** .25 + .85) * s ** -.2; nom = 'Van der Meer (tetrápodos)'; pp = [['Número de estabilidad', 'Ns = (3,75·Nod^0,5/N^0,25 + 0,85)·som^−0,2', `Nod = ${f(q.Nod)}; N = ${N}`, f(Ns, 3)]]; if (Math.abs(q.cot - 1.5) > .01) av = 'Ensayada solo con cot α = 1,5.'; }
  else if (q.pz === 'acr') { Ns = 3.7 / 1.5; nom = 'Van der Meer (acrópodos)'; pp = [['Número de estabilidad', 'Ns = 3,7/1,5 (inicio de avería con margen 1,5; no está en los apuntes)', '', f(Ns, 3)]]; }
  if (Ns) { const Dn = q.H / (D * Ns), W0 = q.gam * Dn ** 3, W = W0 * (q.morro ? 1.5 : 1); out.push({ n: nom, W, Ns, av, p: [['Peralte y ξm', 'som = 2πHs/(g·Tm²); ξm = tanα/√som', `Hs = ${f(q.H)}; Tm = ${f(q.Tm)}`, `${f(s, 4)}; ${f(xi)}`], ...pp, ['Diámetro nominal', 'Dn = Hs/(Δ·Ns)', `${f(q.H)}/(${f(D, 3)}·${f(Ns, 3)})`, f(Dn) + ' m'], ['Peso', 'W = γ·Dn³' + (q.morro ? '·1,5 (morro)' : ''), `${f(q.gam)}·${f(Dn)}³`, f(W) + ' t']] }); }
  return { i: q, fam, Nb, Nr, qb, qr, K, l: out, A, D, R, a, s, xi, may };
}
/* q añade: W adoptado, capas, ds, marea, H, b,hf,e,tm (espaldón), nB, cAc, cRc, gh, ge */
function seccion(q) {
  const P = PIEZAS[q.pz], D = q.gam / q.gw - 1, Dn = (q.W / q.gam) ** (1 / 3), e1 = q.capas * P.k * Dn, W2 = q.W / 10, D2 = (W2 / q.ge) ** (1 / 3), e2 = 2 * D2, W3 = W2 / 15, D3 = (W3 / q.ge) ** (1 / 3), e3 = 2 * D3, B = q.nB * P.k * Dn, Ac = q.cAc * q.H, Rc = q.cRc * q.H;
  // berma de pie (Gerding), respecto a BMVE; coronación a hb = isóbata − altura de berma
  const Dg = q.ge / q.gw - 1; let Db = D2; for (let i = 0; i < 80; i++) { const hb = Math.max(.1, q.iso - Math.max(2 * Db, 1)); const n = q.H / (Dg * (.24 * hb / Db + 1.6) * .5 ** .15); Db = .7 * Db + .3 * n; }
  const hbz = Math.max(.1, q.iso - Math.max(2 * Db, 1)), Wb = q.ge * Db ** 3;
  const p = [['Lado equivalente', 'Dn = (W/γ)^(1/3)', `(${f(q.W)}/${f(q.gam)})^(1/3)`, f(Dn) + ' m'], ['Espesor manto principal', 'e = n·kΔ·Dn', `${q.capas}·${f(P.k)}·${f(Dn)}`, f(e1) + ' m'],
    ['Manto secundario', 'W2 = W/10', `${f(q.W)}/10`, `${f(W2)} t; e = ${f(e2)} m`], ['Manto terciario', 'W3 = W2/15', `${f(W2)}/15`, `${f(W3 * 1000, 0)} kg; e = ${f(e3)} m`],
    ['Berma de coronación', 'B = n·kΔ·Dn', `${q.nB}·${f(P.k)}·${f(Dn)}`, f(B) + ' m'], ['Cota del manto', 'Ac = PMVE + c·H', `${f(q.marea)} + ${f(q.cAc)}·${f(q.H)}`, '+' + f(q.marea + Ac) + ' m'], ['Cota del espaldón', 'Rc = PMVE + c·H', `${f(q.marea)} + ${f(q.cRc)}·${f(q.H)}`, '+' + f(q.marea + Rc) + ' m'],
    ['Berma de pie (Gerding)', 'Hs/(Δ·Dn) = (0,24·hb/Dn + 1,6)·Nod^0,15', `hb = ${f(hbz)} m; Nod = 0,5`, `Dn = ${f(Db)} m; ${f(Wb)} t`]];
  return { i: q, Dn, D, e1, W2, D2, e2, W3, D3, e3, B, Ac, Rc, Db, Wb, hbz, hbm: Math.max(2 * Db, 1), Bb: 3 * Db, p };
}
/* Superficie libre sobre el talud */
const STAM = { '0.1': [1.12, 1.34, .55, 2.58], '1': [1.01, 1.24, .48, 2.15], '2': [.96, 1.17, .46, 1.97], '5': [.86, 1.05, .44, 1.68], '10': [.77, .94, .42, 1.45], 's': [.72, .88, .41, 1.35] };
function gbeta(b, larga) { b = Math.abs(b); return larga ? (b <= 10 ? 1 : b <= 63 ? Math.cos(rad(b - 10)) : .6) : 1 - .0022 * b; }
function funcional(q) { // q: H,Tm,Tp,cot,P,pz,gr,beta,larga,ds,Ac,Rc,Dn,B,secB
  const t = 1 / q.cot, sm = 2 * PI * q.H / (g * q.Tm ** 2), sp = 2 * PI * q.H / (g * q.Tp ** 2), xm = t / Math.sqrt(sm), xp = t / Math.sqrt(sp), H = q.H;
  const st = k => { const c = STAM[k], r = xm < 1.5 ? c[0] * xm : c[1] * xm ** c[2]; return q.P > .3 ? Math.min(r, c[3]) : r; };
  const gb = gbeta(q.beta, q.larga), x = q.ds / H, gh = x >= 4 ? 1 : 1 - .03 * (4 - Math.max(1, x)) ** 2, gr = xp > 4 ? 1 : q.gr, G = gr * gb * gh;
  const ru2 = st('2') * H, ruW = Math.min(1.5 * xp * G, 3 * G) * H, [Au, Bu, Ad, Bd] = PIEZAS[q.pz].run, ruL = Au * (1 - Math.exp(Bu * xm)) * H, rdL = Ad * (1 - Math.exp(Bd * xm)) * H;
  const R = [{ n: 'Van der Meer y Stam, 2 %', v: ru2, f: xm < 1.5 ? 'Ru = a·ξm·Hs' : 'Ru = b·ξm^c·Hs' + (q.P > .3 ? ' ≤ 1,97·Hs' : ''), s: `ξm = ${f(xm)}` }, { n: 'Van der Meer y de Waal, 2 %', v: ruW, f: 'Ru = 1,5·ξop·γ·Hs ≤ 3·γ·Hs', s: `ξop = ${f(xp)}; γ = ${f(gr)}·${f(gb)}·${f(gh)} = ${f(G)}` }, { n: 'Losada y Giménez-Curto', v: ruL, f: 'Ru = Au·(1 − e^(Bu·Ir))·H', s: `Au = ${f(Au)}; Bu = ${f(Bu)}` }, { n: 'Descenso (Losada)', v: rdL, f: 'Rd = Ad·(1 − e^(Bd·Ir))·H', s: `Ad = ${f(Ad)}; Bd = ${f(Bd)}` }];
  const rt = Math.sqrt(g * H ** 3), oa = interp([1, 1.5, 2, 3, 4], [.008, .01, .013, .016, .019], q.cot), ob = interp([1, 1.5, 2, 3, 4], [20, 20, 22, 32, 47], q.cot);
  const qO = g * H * q.Tm * oa * Math.exp(-ob * q.Ac / H * Math.sqrt(sm / (2 * PI)) / gr), [ba, bb] = { A: [1.8e-7, 2.3], A11: [6.8e-8, 2.65], B: [1.6e-9, 3.18], C: [5.3e-9, 3.5], D: [1e-9, 2.82] }[q.secB], qB = g * H * q.Tm * ba * ((q.Rc / H) ** 2 * Math.sqrt(sm / (2 * PI))) ** -bb;
  const qJ = xp < 2 ? .06 * rt * Math.sqrt(t / sp) * Math.exp(-5.2 * q.Rc / H * Math.sqrt(sp) / t / G) : .2 * rt * Math.exp(-2.6 * q.Rc / H / G), qW = 8e-5 * rt * Math.exp(3.1 * (ru2 - q.Rc) / H);
  const Q = [{ n: 'Owen (cota del manto)', v: qO * 1000, f: 'q = g·Hs·Tm·a·e^(−b·(Rc/Hs)·√(som/2π)/γr)', s: `a = ${f(oa, 4)}; b = ${f(ob, 1)}; Rc = ${f(q.Ac)}` }, { n: 'Bradbury, Allsop y Stephens', v: qB * 1000, f: 'q = g·Hs·Tm·a·[(Rc/Hs)²·√(som/2π)]^−b', s: `a = ${fe(ba)}; b = ${f(bb)}; Rc = ${f(q.Rc)}` }, { n: 'Van der Meer y Janssen', v: qJ * 1000, f: xp < 2 ? 'q = 0,06·√(gHs³)·√(tanα/sop)·e^(−5,2·…)' : 'q = 0,2·√(gHs³)·e^(−2,6·Rc/(Hs·γ))', s: `γ = ${f(G)}; Rc = ${f(q.Rc)}` }, { n: 'Van der Meer y de Waal', v: qW * 1000, f: 'q = 8·10⁻⁵·√(gHs³)·e^(3,1·(Ru2% − Rc)/Hs)', s: `Ru2% = ${f(ru2)}; Rc = ${f(q.Rc)}` }];
  const rh = q.Rc / H, c1 = rh <= -1.13 ? .8 : rh <= 1.2 ? .46 - .3 * rh : .1, b = -5.42 * sp + .0323 * H / q.Dn - .0017 * (q.B / q.Dn) ** 1.84 + .51, c2 = Math.min(.75, Math.max(.075, (.031 * H / q.Dn - .24) * q.Rc / q.Dn + b)), cB = Math.min(1, .1 * xm * xm), cS = .6 * xm * xm / (6.6 + xm * xm);
  const C = [{ n: 'Transmisión, Van der Meer', v: c1, f: 'Ct = 0,46 − 0,3·Rc/Hs, entre 0,10 y 0,80', s: `Rc/Hs = ${f(rh)}` }, { n: "Transmisión, d'Angremond", v: c2, f: 'Ct = (0,031·Hs/Dn − 0,24)·Rc/Dn + b', s: `b = ${f(b, 3)}; límites 0,075–0,75` }, { n: 'Reflexión, Seelig y Ahrens', v: cS, f: 'CR = 0,6·ξ²/(6,6 + ξ²)', s: `ξ = ${f(xm)}` }, { n: 'Reflexión, Battjes (talud liso)', v: cB, f: 'CR = 0,1·ξ² ≤ 1', s: `ξ = ${f(xm)}` }];
  return { i: q, gb, gh, gr, oa, ob, ba, bb, R, Q, C, ru2, xm, xp, G, sm, sp };
}
/* Espaldón en L. Cotas respecto al nivel de cálculo. q: H,Tm,ds,cot,beta,Ac,Bb(berma),nB, zc, b,hf,e,tm,gh(t/m3),gw,mu, ru2,gr */
function espaldon(q) {
  const rg = q.gw * g, a = Math.atan(1 / q.cot), top = q.zc + q.hf, L = onda(q.Tm, q.ds).L, out = [];
  const A1 = q.b * q.e, A2 = q.tm * Math.max(0, q.hf - q.e), area = q.area || A1 + A2, Wt = area * q.gh * g, xg = q.area ? q.b / 2 : (A1 * q.b / 2 + A2 * (q.b - q.tm / 2)) / area; // muro en el lado mar; brazo a la arista de tierra
  const emp = q.zc < 0 ? -q.zc * q.b * rg : 0, Mst = Wt * xg - emp * q.b / 2;
  const cs = (n, Fh, Mh, U, xU, lim, p) => { const Csd = Fh > 0 ? q.mu * (Wt - emp - U) / Fh : Infinity, Mv = Mh, Csv = Mv > 0 ? (Mst - U * xU) / Mv : Infinity; p.push(['Deslizamiento', 'CSD = μ·(W − U)/Fh', `${f(q.mu)}·(${f(Wt - emp, 1)} − ${f(U, 1)})/${f(Fh, 1)}`, f(Csd)], ['Vuelco', 'CSV = (Mw − Mu)/Mh', `(${f(Mst, 1)} − ${f(U * xU, 1)})/${f(Mh, 1)}`, f(Csv)]); out.push({ n, Fh, Mh, U, Csd, Csv, lim, p }); };
  // Martín y Losada
  const Ru = q.ru2, s = Math.max(0, q.H * (1 - q.Ac / Ru)), al = 2 * Ru / q.H * Math.cos(a) ** 2 * Math.cos(rad(q.beta)) ** 2, lb = .8 * Math.exp(-10.9 * q.Bb / L), P1 = al * rg * s, P2 = lb * P1;
  const z1 = Math.min(top, q.Ac + s), hA = Math.max(0, z1 - Math.max(q.Ac, q.zc)), hB = Math.max(0, Math.min(q.Ac, top) - q.zc);
  cs('Martín y Losada, dinámica', P1 * hA + P2 * hB, P1 * hA * (Math.max(q.Ac, q.zc) - q.zc + hA / 2) + P2 * hB * hB / 2, P2 * q.b / 2, 2 * q.b / 3, [1.2, 1.4], [['Ancho de lámina', 's = H·(1 − Ac/Ru)', `${f(q.H)}·(1 − ${f(q.Ac)}/${f(Ru)})`, f(s) + ' m'], ['Coeficiente α', '2·(Ru/H)·cos²β·cos²θ', `2·${f(Ru / q.H)}·${f(Math.cos(a) ** 2, 3)}·${f(Math.cos(rad(q.beta)) ** 2, 3)}`, f(al)], ['Coeficiente λ', '0,8·e^(−10,9·B/L)', `B = ${f(q.Bb)}; L = ${f(L, 1)}`, f(lb)], ['Presiones', 'Pd1 = α·ρg·s; Pd2 = λ·Pd1', '', `${f(P1, 1)}; ${f(P2, 1)} kN/m²`], ['Fuerza horizontal', 'Fh = Pd1·h1 + Pd2·h2', `${f(P1, 1)}·${f(hA)} + ${f(P2, 1)}·${f(hB)}`, f(P1 * hA + P2 * hB, 1) + ' kN/m'], ['Subpresión', 'U = b·Pd2/2', `${f(q.b)}·${f(P2, 1)}/2`, f(P2 * q.b / 2, 1) + ' kN/m']]);
  const hl = q.H / L, mx = [.02, .03, .037, .046, .06, .075], mu = interp([1, 2, 3], [interp(mx, [1, .65, .57, .5, .46, .45], hl), interp(mx, [1, .62, .51, .43, .38, .365], hl), interp(mx, [1, .59, .48, .39, .32, .3], hl)], q.nB), zt = q.Ac + s, ph = z => mu * rg * Math.max(0, zt - z), h = Math.max(0, Math.min(zt, top) - q.zc), pb = ph(q.zc), pt = ph(q.zc + h), F = (pb + pt) / 2 * h, M = pt * h * h / 2 + (pb - pt) * h * h / 6;
  cs('Martín y Losada, pseudohidrostática', F, M, pb * q.b / 2, 2 * q.b / 3, [1.2, 1.4], [['Coeficiente μ', 'gráfico, n piezas y H/L', `n = ${q.nB}; H/L = ${f(hl, 3)}`, f(mu)], ['Presión en la base', 'Ph = μ·ρg·(s + Ac − z)', `${f(mu)}·${f(rg)}·(${f(s)} + ${f(q.Ac)} − ${f(q.zc)})`, f(pb, 1) + ' kN/m²'], ['Fuerza horizontal', '∫Ph dz', `altura ${f(h)} m`, f(F, 1) + ' kN/m'], ['Subpresión', 'U = b·Ph/2', '', f(pb * q.b / 2, 1) + ' kN/m']]);
  // Günbak y Göcke
  const xi = Math.tan(a) / Math.sqrt(q.H / L0(q.Tm)), RuG = xi < 2.5 ? .4 * xi * q.H : q.H, y = Math.max(0, (RuG - q.Ac) / Math.sin(a) * Math.sin(rad(15)) / Math.cos(a - rad(15))), S = Math.max(0, q.Ac - q.zc), hy = Math.min(q.hf, S + y), Pm = rg * y / 2, Ph = rg * (y + S), Pt = rg * Math.max(0, y + S - hy), Fg = Pm * hy + (Ph + Pt) / 2 * hy, Mg = Pm * hy * hy / 2 + Pt * hy * hy / 2 + (Ph - Pt) * hy * hy / 6, Pb = Ph + .5 * Pm;
  cs('Günbak y Göcke', Fg, Mg, Pb * q.b / 2, 2 * q.b / 3, [1.4, 1.4], [['Remonte', 'Ru = 0,4·ξ·H si ξ < 2,5; si no Ru = H', `ξ = ${f(xi)}`, f(RuG) + ' m'], ['Espesor de lámina', 'y = (Ru − Ac)/senα · sen15°/cos(α − 15°)', `(${f(RuG)} − ${f(q.Ac)})/${f(Math.sin(a), 3)}·…`, f(y) + ' m'], ['Presiones', 'Pm = γw·y/2; Ph = γw·(y + S)', `S = ${f(S)} m`, `${f(Pm, 1)}; ${f(Ph, 1)} kN/m²`], ['Fuerza horizontal', 'Pm·h + ley hidrostática', `h = ${f(hy)} m`, f(Fg, 1) + ' kN/m'], ['Subpresión', 'Pb = Ph + 0,5·Pm, triangular', '', f(Pb * q.b / 2, 1) + ' kN/m']]);
  // Expresión de los apuntes (Pedersen)
  const l0 = L0(q.Tm), rr = q.gr * Ru / top, dd = Math.max(0, top - q.Ac) / q.hf, sq = Math.sqrt(l0 / q.Bb), t1 = Math.max(0, -1.25 + 1.8 * rr + .82 * dd + .16 * sq), t2 = Math.max(0, -.6 + .4 * rr + .27 * dd + .16 * sq - 1.03 * q.zc / q.hf), FP = .5 * rg * q.hf ** 2 * t1 * t1, UP = .5 * rg * q.hf * q.b * t2 * t2;
  cs('Pedersen (expresión de los apuntes)', FP, FP * q.hf / 2, UP, 2 * q.b / 3, [1.2, 1.4], [['Fuerza horizontal', '0,5·ρg·hf²·(−1,25 + 1,80·γf·Ru/Rc + 0,82·(Rc−Ac)/hf + 0,16·√(L0/Ba))²', `γf·Ru/Rc = ${f(rr)}; paréntesis = ${f(t1, 3)}`, f(FP, 1) + ' kN/m'], ['Subpresión', '0,5·ρg·hf·Be·(−0,6 + 0,40·γf·Ru/Rc + 0,27·(Rc−Ac)/hf + 0,16·√(L0/Ba) − 1,03·Wc/hf)²', `paréntesis = ${f(t2, 3)}`, f(UP, 1) + ' kN/m'], ['Brazo', 'los apuntes no lo dan: se adopta hf/2', '', f(q.hf / 2) + ' m']]);
  const lim = interp([-.75, -.5, -.25, 0, .25, .5, .75], [4, 3.2, 2.3, 1.4, .95, .5, 0], q.Ac / q.H), Hx = 1.5 * q.H;
  return { i: q, L, mu, emp, Mst, l: out, Wt, xg, area, top, s, Ru, P1, P2, apl: { ok: q.Bb / q.H >= lim && xi > 3, lim, xi, bh: q.Bb / q.H }, iri: { ft: (q.Ac + (q.marea || 0)) / Hx, fc: top / Hx } };
}

/* ---------- Dique vertical ---------- */
/* Tanimoto: tamaño de la protección de la banqueta. hp = profundidad de cimentación */
function tanimoto(q) { // Hs,T,hp,BM,ge,gw
  const L = onda(q.T, q.hp).L, x = 4 * PI * q.hp / L, k = x / Math.sinh(x) * Math.sin(2 * PI * q.BM / L) ** 2, k3 = Math.cbrt(Math.max(k, 1e-6)), v = 1.3 * (1 - k) / k3 * q.hp / q.Hs + 1.8 * Math.exp(-1.5 * (1 - k) ** 2 / k3 * q.hp / q.Hs), Ns = Math.max(1.8, v), D = q.ge / q.gw - 1, Dn = q.Hs / (D * Ns), W = q.ge * Dn ** 3;
  return { i: q, L, k, Ns, Dn, W, p: [['κ', '(4πh′/L′)/senh(4πh′/L′)·sen²(2πBM/L′)', `h′ = ${f(q.hp)}; L′ = ${f(L, 1)}; BM = ${f(q.BM)}`, f(k, 4)], ['Número de estabilidad', 'Ns = máx{1,8; 1,3·(1−κ)/κ^⅓·h′/Hs + 1,8·e^(−1,5·(1−κ)²/κ^⅓·h′/Hs)}', '', f(Ns)], ['Escollera de protección', 'Dn50 = Hs/(Δ·Ns); W = γ·Dn³', `${f(q.Hs)}/(${f(D, 3)}·${f(Ns)})`, `${f(Dn)} m; ${f(W)} t`]] };
}
/* q: HD,Hs,T,beta,h,hp,d,hc,m,gw,BM,taka */
function goda(q) {
  const b = Math.cos(rad(q.beta)), rg = q.gw * g, L = onda(q.T, q.h).L, x = 4 * PI * q.h / L, hb = q.h + 5 * q.Hs * q.m, a1 = .6 + .5 * (x / Math.sinh(x)) ** 2, a2 = Math.max(0, Math.min((hb - q.d) / (3 * hb) * (q.HD / q.d) ** 2, 2 * q.d / q.HD)), a3 = 1 - q.hp / q.h * (1 - 1 / Math.cosh(2 * PI * q.h / L));
  let aI = 0; if (q.taka) { const d11 = .93 * (q.BM / L - .12) + .36 * ((q.h - q.d) / q.h - .6), d22 = -.36 * (q.BM / L - .12) + .93 * ((q.h - q.d) / q.h - .6), d1 = d11 <= 0 ? 20 * d11 : 15 * d11, d2 = d22 <= 0 ? 4.9 * d22 : 3 * d22; aI = Math.min(2, q.HD / q.d) * (d2 <= 0 ? Math.cos(d2) / Math.cosh(d1) : 1 / (Math.cosh(d1) * Math.sqrt(Math.cosh(d2)))); }
  const as = Math.max(a2, aI), eta = .75 * (1 + b) * q.HD, p1 = .5 * (1 + b) * (a1 + as * b * b) * rg * q.HD, p3 = a3 * p1, hx = Math.min(eta, q.hc), p2 = eta > q.hc ? p1 * (1 - q.hc / eta) : 0, pu = .5 * (1 + b) * a1 * a3 * rg * q.HD;
  const Fh = .5 * (p1 + p3) * q.hp + .5 * (p1 + p2) * hx, Mh = (2 * p1 + p3) * q.hp ** 2 / 6 + .5 * (p1 + p2) * q.hp * hx + (p1 + 2 * p2) * hx ** 2 / 6;
  return { i: q, L, hb, a1, a2, a3, aI, as, eta, p1, p2, p3, pu, Fh, Mh, hx, p: [['Profundidad de rotura', 'hb = hs + 5·Hs·tanθ', `${f(q.h)} + 5·${f(q.Hs)}·${f(q.m, 4)}`, f(hb) + ' m'], ['α1', '0,6 + 0,5·[(4πhs/L)/senh(4πhs/L)]²', `L = ${f(L, 1)} m`, f(a1, 3)], ['α2', 'mín{(hb−d)/(3hb)·(HD/d)²; 2d/HD}', `d = ${f(q.d)}; HD = ${f(q.HD)}`, f(a2, 3)], ['α3', '1 − (h′/hs)·[1 − 1/cosh(2πhs/L)]', `h′ = ${f(q.hp)}`, f(a3, 3)], ...(q.taka ? [['αI (Takahashi)', 'αI = αI0·αI1; α* = máx(α2, αI)', `BM/L = ${f(q.BM / L, 3)}; d/h = ${f(q.d / q.h)}`, f(aI, 3)]] : []), ['Altura de presión', 'η* = 0,75·(1 + cosβ)·HD', '', f(eta) + ' m'], ['p1', '0,5·(1+cosβ)·(α1 + α*·cos²β)·ρg·HD', `α* = ${f(as, 3)}`, f(p1, 1) + ' kN/m²'], ['p2', 'p1·(1 − hc/η*)', `hc = ${f(q.hc)}`, f(p2, 1) + ' kN/m²'], ['p3', 'α3·p1', '', f(p3, 1) + ' kN/m²'], ['pu', '0,5·(1+cosβ)·α1·α3·ρg·HD', '', f(pu, 1) + ' kN/m²'], ['Fuerza horizontal', '½(p1+p3)·h′ + ½(p1+p2)·hc*', '', f(Fh, 0) + ' kN/m'], ['Momento en la base', '⅙(2p1+p3)h′² + ½(p1+p2)h′hc* + ⅙(p1+2p2)hc*²', '', f(Mh, 0) + ' kN·m/m']] };
}
function sainflou(H, T, h, hp, hc, gw) { const o = onda(T, h), k = 2 * PI / o.L, h0 = PI * H * H / o.L / Math.tanh(k * h), rg = gw * g, p2 = rg * H / Math.cosh(k * h), p1 = (p2 + rg * h) * (H + h0) / (h + H + h0), R = H + h0, hx = Math.min(R, hc), pt = p1 * (1 - hx / R), pb = p1 - (p1 - p2) * hp / h; return { h0, p1, p2, Fh: .5 * (p1 + pb) * hp + .5 * (p1 + pt) * hx, Mh: (2 * p1 + pb) * hp * hp / 6 + .5 * (p1 + pt) * hp * hx + (p1 + 2 * pt) * hx * hx / 6 }; }
/* Geometría y pesos del cajón. q: B,Le,Hc(puntal),nx(manga),ny(eslora),te,ti,ts,z(zapata), gc,gf,gs, hsup(superestructura sobre cajón), be (ancho espaldón), Bl */
function cajon(q) {
  const lx = (q.B - 2 * q.te - (q.nx - 1) * q.ti) / q.nx, ly = (q.Le - 2 * q.te - (q.ny - 1) * q.ti) / q.ny, nc = q.nx * q.ny, hf = q.Hc - q.ts, Vz = 2 * q.z * q.Le * q.ts, Vs = q.B * q.Le * q.ts + Vz, Vc = nc * lx * ly, Vf = (q.B * q.Le - Vc) * hf, P = (Vs + Vf) * q.gc, KG = (Vs * q.ts / 2 + Vf * (q.ts + hf / 2)) / (Vs + Vf);
  return { lx, ly, nc, hf, Vs, Vf, Vc, P, KG, Vh: Vs + Vf, ok: lx > .5 && ly > .5, rel: Vc * hf * q.gf };
}
/* Estabilidad naval con lastre de agua hl en todas las celdas incomunicadas (o sólido) */
function naval(q, hl) {
  const c = cajon(q), nl = q.esq ? c.nc - 4 : c.nc, gl = q.lastre === 'agua' ? q.gw : 2.3, Wl = nl * c.lx * c.ly * hl * gl, P = c.P + Wl, KG = (c.P * c.KG + Wl * (q.ts + hl / 2)) / P, V = P / q.gw, Vz = 2 * q.z * q.Le * q.ts, T = (V - Vz) / (q.B * q.Le), KC = (Vz * q.ts / 2 + q.B * q.Le * T * T / 2) / V, I = q.Le * q.B ** 3 / 12, is = q.lastre === 'agua' && hl > 0 ? nl * c.ly * c.lx ** 3 / 12 : 0, rho = (I - is) / V;
  return { hl, P, T, Fb: q.Hc - T, KG, KC, rho, GM: KC + rho - KG };
}
function navalOpt(q) { const t = []; const c = cajon(q); for (let h = 0; h <= Math.min(10, c.hf); h += .5) t.push(naval(q, h)); const ok = t.filter(r => r.GM >= .5 && r.Fb >= 4), o = ok[0] || null; return { t, o }; }
/* Comprobación en servicio en un nivel. G: goda; hp sumergido; superestructura: losa ancho B·hl + espaldón be·he (lado mar) */
function estab(q, G, hp) {
  const c = cajon(q), W1 = (c.P + c.rel) / q.Le, he = Math.max(0, q.zE - q.zK - q.hl), W2 = q.B * q.hl * q.gs, W3 = q.be * he * q.gs, W = (W1 + W2 + W3) * g, E = (q.B * hp + 2 * q.z * q.ts) * q.gw * g, Wp = W - E, Mw = (W1 * q.B / 2 + W2 * q.B / 2 + W3 * (q.B - q.be / 2)) * g - E * q.B / 2;
  const U = .5 * G.pu * q.B, MU = 2 / 3 * U * q.B, CSD = q.mu * (Wp - U) / G.Fh, CSV = (Mw - MU) / G.Mh, N = Wp - U, x = (Mw - MU - G.Mh) / N, ex = q.B / 2 - x, pm = N <= 0 || x <= 0 ? Infinity : ex <= q.B / 6 ? N / q.B * (1 + 6 * Math.abs(ex) / q.B) : 2 * N / (3 * x);
  return { W, E, Wp, U, MU, Mw, CSD, CSV, N, ex, x, pm, W1, W2, W3, p: [['Peso del cajón relleno', '(hormigón + relleno)/eslora', `(${f(c.P, 0)} + ${f(c.rel, 0)})/${f(q.Le)}`, f(W1, 1) + ' t/m'], ['Superestructura', 'losa + espaldón', `${f(W2, 1)} + ${f(W3, 1)}`, f(W2 + W3, 1) + ' t/m'], ['Peso sumergido', 'W = (ΣP − γw·B·h′)·g', `${f(W, 0)} − ${f(E, 0)}`, f(Wp, 0) + ' kN/m'], ['Subpresión del oleaje', 'Fu = pu·B/2', `${f(G.pu, 1)}·${f(q.B)}/2`, f(U, 0) + ' kN/m'], ['Deslizamiento', 'CSD = μ·(W − Fu)/Fh', `${f(q.mu)}·(${f(Wp, 0)} − ${f(U, 0)})/${f(G.Fh, 0)}`, f(CSD)], ['Vuelco', 'CSV = (W·t − Mu)/MH', `(${f(Mw, 0)} − ${f(MU, 0)})/${f(G.Mh, 0)}`, f(CSV)], ['Excentricidad', 'e = B/2 − ΣM/N', `N = ${f(N, 0)} kN/m`, f(ex) + ' m'], ['Tensión máxima en banqueta', ex <= q.B / 6 ? 'N/B·(1 + 6e/B)' : '2N/(3x)', '', f(pm, 0) + ' kN/m²']] };
}
function franco(Hs, Rc, beta, larga, gs) { const b = Math.abs(beta), gb = larga ? (b <= 37 ? Math.cos(rad(b)) : .79) : (b <= 20 ? .83 : .83 * Math.cos(rad(20 - b))), q = .082 * Math.sqrt(g * Hs ** 3) * Math.exp(-3 * Rc / Hs / (gb * gs)); return { q: q * 1000, gb }; }

/* ---------- Lectura de ficheros de Portus ---------- */
const norm = s => s.normalize('NFD').replace(/[\u0300-\u036f]/g, '').toLowerCase();
const ROLES = [['hs', /hm0|hs\b|signif|vhm0/, /max|viento|fondo|swell|wind/], ['tp', /pico|\btp\b|peak/, /direc|dir\b|viento/], ['tm', /tm ?0?2|medio|\btm\b|tz\b|mean per/, /direc|dir\b|viento|proced/], ['dir', /direc|\bdir|proced|dmd/, /viento|fondo|swell|wind|corriente|propag|pico/]];
function parsePortus(txt) {
  const li = txt.split(/\r?\n/); let hi = -1, sep = '\t';
  const num = s => { const v = s.trim(); if (v === '') return NaN; const x = +(v.includes(',') && !v.includes('.') ? v.replace(',', '.') : v); return x; };
  const fecha = s => { const m = s.trim().match(/^"?(\d{4})[-/\s;](\d{1,2})[-/\s;](\d{1,2})(?:[\sT;]+(\d{1,2})(?![\d.,])(?::(\d{2}))?)?/); if (m) return Date.UTC(+m[1], m[2] - 1, +m[3], +(m[4] || 0), +(m[5] || 0)); const e = s.trim().match(/^"?(\d{1,2})[-/](\d{1,2})[-/](\d{4})(?:[ T]+(\d{1,2})(?::?(\d{2}))?)?/); return e ? Date.UTC(+e[3], e[2] - 1, +e[1], +(e[4] || 0), +(e[5] || 0)) : NaN; };
  let first = -1; for (let i = 0; i < Math.min(li.length, 400); i++) if (isFinite(fecha(li[i])) && li[i].split(/[\t;,]| {2,}|\s/).length > 2) { first = i; break; }
  if (first < 0) throw new Error('No se encuentra ninguna línea que empiece por una fecha (AAAA MM DD HH o AAAA-MM-DD HH:MM).');
  const L = li[first]; sep = L.includes('\t') ? '\t' : L.includes(';') ? ';' : /,/.test(L) && L.split(',').length > 2 && !/\d,\d+\s/.test(L) ? ',' : /\s+/;
  for (let i = first - 1; i >= 0; i--) if (li[i].trim()) { hi = i; break; }
  const cut = l => sep instanceof RegExp ? l.trim().split(sep) : l.split(sep), c0 = cut(L); let nd = 1; // columnas que ocupa la fecha
  if (/^"?\d{4}$/.test(c0[0].trim())) nd = 4; else if (/^\d{4}[-/]\d/.test(c0[0].trim()) && !/[ T]\d/.test(c0[0].trim()) && /^\d{1,2}(:\d{2})?/.test((c0[1] || '').trim()) && /:/.test(c0[1])) nd = 2;
  let head = hi >= 0 ? cut(li[hi]).map(s => s.replace(/"/g, '').trim()) : [], nv = c0.length - nd; while (nv > 0 && c0[nd + nv - 1].trim() === '') nv--;
  if (head.length && head[head.length - 1] === '') head = head.filter((x, i) => i < nd || x); const cols = head.length - nd === nv ? head.slice(nd) : head.length - 1 === nv ? head.slice(1) : head.length >= nv ? head.slice(-nv) : [];
  while (cols.length < nv) cols.push('Columna ' + (cols.length + 1));
  const t = [], v = cols.map(() => []); let malas = 0, nulos = 0;
  for (let i = first; i < li.length; i++) { if (!li[i].trim()) continue; const c = cut(li[i]), T = fecha(c.slice(0, nd).join(' ')); if (!isFinite(T)) { malas++; continue; } t.push(T); for (let j = 0; j < nv; j++) { let x = num(c[nd + j] || ''); if (x <= -99) { x = NaN; nulos++; } v[j].push(x); } }
  return { t, cols, v: v.map(a => Float32Array.from(a)), malas, nulos };
}
/* Une varios ficheros por fecha: variables distintas se añaden, las repetidas se completan */
function unir(A) {
  const key = new Map(), cols = [], T = []; for (const a of A) for (const t of a.t) if (!key.has(t)) { key.set(t, 0); T.push(t); } T.sort((x, y) => x - y); T.forEach((t, i) => key.set(t, i)); const v = [];
  let dup = 0, tot = 0; for (const a of A) { tot += a.t.length; a.cols.forEach((c, j) => { let k = cols.indexOf(c); if (k < 0) { k = cols.push(c) - 1; v.push(new Float32Array(T.length).fill(NaN)); } a.t.forEach((t, i) => { const x = a.v[j][i]; if (x === x) v[k][key.get(t)] = x; }); }); }
  dup = tot - T.length; return { t: T, cols, v, malas: A.reduce((s, a) => s + a.malas, 0), nulos: A.reduce((s, a) => s + a.nulos, 0), dup };
}
function roles(cols) { const n = cols.map(norm), r = {}; for (const [k, si, no] of ROLES) { let i = n.findIndex(c => si.test(c) && !no.test(c)); if (k === 'dir' && i < 0) i = n.findIndex(c => /direc|\bdir|proced/.test(c) && !/viento/.test(c)); r[k] = i; } return r; }
function serie(D, r) { // aplica columnas y depura
  const n = D.t.length, col = i => i >= 0 ? D.v[i] : new Float32Array(n).fill(NaN), hs = Float32Array.from(col(r.hs)); let fuera = 0;
  for (let i = 0; i < n; i++) if (hs[i] < 0 || hs[i] > 25) { hs[i] = NaN; fuera++; }
  const dt = []; for (let i = 1; i < Math.min(n, 4000); i++) dt.push(D.t[i] - D.t[i - 1]); dt.sort((a, b) => a - b); const paso = (dt[dt.length >> 1] || 36e5) / 36e5; let val = 0; for (const h of hs) if (h === h) val++;
  const span = (D.t[n - 1] - D.t[0]) / 36e5 + paso; return { t: D.t, hs, tp: col(r.tp), tm: col(r.tm), dir: col(r.dir), n, val, paso, anos: val * paso / 8766, span: span / 8766, cob: Math.min(1, val * paso / span), fuera };
}
const enSector = (d, c, a) => { const x = Math.abs(((d - c) % 360 + 540) % 360 - 180); return x <= a / 2; };
function sintetica() { // 12 años horarios, solo para probar la lectura; NO son medidas
  const R = rng(7), N = () => { let z = 0; for (let i = 0; i < 12; i++) z += R(); return z - 6; }, o = ['SERIE SINTÉTICA DE PRUEBA - NO SON MEDIDAS DE PUERTOS DEL ESTADO', 'Fecha (GMT)\tAltura Signif. del Oleaje(m)\tPeriodo Medio Tm02(s)\tPeriodo de Pico(s)\tDirecc. Media de Proced.(0=N,90=E)'];
  const t0 = Date.UTC(2012, 0, 1); let z = 0, sw = 0, st = [];
  for (let i = 0; i < 105192; i++) { const d = i / 24, inv = .5 + .5 * Math.cos(2 * PI * (d - 20) / 365.25); z = .985 * z + .172 * N(); sw = .995 * sw + .1 * N(); if (R() < .0009 * (.35 + 1.3 * inv)) st.push([i + 20, .6 + .95 * (-Math.log(1 - R())) ** .6, 14 + 22 * R()]); st = st.filter(s => i - s[0] < 4 * s[2]); let e = 0; for (const s of st) e += s[1] * Math.exp(-(((i - s[0]) / s[2]) ** 2)); const h = Math.max(.35, 1.35 * Math.exp(.26 * z) * (.88 + .28 * inv) + e), tp = Math.max(4.5, 5.9 * h ** .32 + 2.6 * inv + .9 * sw + .5 * N()), dir = ((sw > .9 ? 335 : 28) + 16 * z + 5 * N() + 720) % 360, D = new Date(t0 + i * 36e5), nul = R() < .012, q = x => String(x).padStart(2, '0');
    o.push(`${D.getUTCFullYear()} ${q(D.getUTCMonth() + 1)} ${q(D.getUTCDate())} ${q(D.getUTCHours())}\t` + (nul ? '-9999.9\t-9999.9\t-9999.9\t-9999.9' : `${h.toFixed(2)}\t${(tp * .74).toFixed(2)}\t${tp.toFixed(2)}\t${dir.toFixed(0)}`)); }
  return o.join('\n');
}
const API = { FDD, yTr, ajustaFDD, hsFDD, maxAnuales, enArco, RUMBOS, CD, resumen, gamaTp, PS, g, f, fe, interp, L0, onda, snell, weibullMV, Fw, Pa, Hret, banda, pot, ajusteTp, regMedio, rom, fig73, wegA, wegB, hbSPM, hbGoda, h0equiv, TAB, coef, rotura, godaSurf, PIEZAS, KD, manto, seccion, funcional, espaldon, tanimoto, goda, sainflou, cajon, naval, navalOpt, estab, franco, parsePortus, unir, roles, serie, enSector, sintetica };
if (typeof module !== 'undefined') module.exports = API;
