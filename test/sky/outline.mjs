// 天空轮廓 (src/engine/skyline.js makeOutline) 的验收.   node test/sky/outline.mjs [scenes.txt | "code mode el D [fix]" …] [--strict]
//   env: NPX = 天空图边长 (默认 1200, 一个像素约 0.15°), COV = 取样网格 "h,u,v", SRC = src 目录的 file URL
//
// 解决什么: 轮廓是 "晕在天球上占的区域的边界线", 少一段就不是轮廓了. 两项独立的检验:
//   (1) 漏水: 把平行光晕按规则网格取样, 每个点闭式平移到发散光天空 (warpPt), 得到 "有像" 的像素; 轮廓画成墙 (加粗 3 像素);
//       从确实空白的地方往里灌水, 灌到的地方不该有像. 两个投影 (以灯为中心 / 以灯的对跖点为中心), 各算离中心 100° 以内.
//       种子: 圆盘边缘一圈没有像 → 从圆盘外面; 半径 ≥ 12 块 (约 14°) 的空白 → 从它的中心 (点很稀的有像区域里的小空白不能当种子).
//   (2) 三维对账: 折叠线 / 降秩线 (F / A) ↔ 引擎的观测者焦散线 (obs1 / obs2), 末端点轨迹 (M) ↔ 引擎的三维边界线 (bdry1),
//       量的是三维距离 / 离眼距离 (只看天空会把不同的线看成重合).
// 合格 (--strict 时不合格退出码 1): 两个投影都不漏; 引擎线 → 我的线 95% 分位 ≤ 1e-3.
import fs from 'node:fs';
const SRC = process.env.SRC || new URL('../../src/', import.meta.url).href;
globalThis.onmessage = null;
await import(SRC + 'worker.js');
let response = null;
globalThis.postMessage = m => { response = m; };
const run = (kind, args) => { globalThis.onmessage({ data: { kind, args } }); const r = response; response = null; if (!r.ok) throw new Error(kind + ': ' + r.error); return r.data; };
const CR = await import(SRC + 'engine/crystal.js'), SK = await import(SRC + 'engine/skyline.js');
const DEG = Math.PI / 180, TWO = 2 * Math.PI, NPX = +(process.env.NPX || 1200), TOL = 3, N = NPX;
const argv = process.argv.slice(2).filter(a => a !== '--strict'), strict = process.argv.includes('--strict');
const scenes = argv.length && !/\.txt$/.test(argv[0]) ? argv
  : fs.readFileSync(argv[0] || new URL('./scenes.txt', import.meta.url), 'utf8').split(/\r?\n/).map(s => s.trim()).filter(s => s && !s.startsWith('#'));
// 等面积鱼眼, 中心 = 仰角 sig 的方向 (方位 0); 画面右手 = 面朝中心时的右手
const mkSky = sigDeg => { const s = sigDeg * DEG, L = [Math.cos(s), 0, Math.sin(s)], up = [-Math.sin(s), 0, Math.cos(s)];
  return (vx, vy, vz) => { const c = vx * L[0] + vz * L[2], a = -vy, b = vx * up[0] + vz * up[2], pn = Math.hypot(a, b), f = pn > 1e-15 ? Math.sqrt(Math.max(0, 2 * (1 - c))) / pn * N / 4 : 0, x = Math.floor(N / 2 + a * f), y = Math.floor(N / 2 - b * f); return x < 0 || y < 0 || x >= N || y >= N ? -1 : y * N + x; }; };
const dilate = (m, r) => { let a = m; for (let it = 0; it < r; it++) { const o = new Uint8Array(a); for (let y = 1; y < N - 1; y++) for (let x = 1; x < N - 1; x++) { const i = y * N + x; if (!a[i] && (a[i - 1] || a[i + 1] || a[i - N] || a[i + N])) o[i] = 1; } a = o; } return a; };
const rad = i => Math.hypot(i % N - N / 2, ((i / N) | 0) - N / 2);
const segD = (x, y, z, c) => { let best = Infinity; for (let i = 0; i + 5 < c.length; i += 3) { const ax = c[i], ay = c[i + 1], az = c[i + 2], bx = c[i + 3] - ax, by = c[i + 4] - ay, bz = c[i + 5] - az, l2 = bx * bx + by * by + bz * bz; let t = l2 > 0 ? ((x - ax) * bx + (y - ay) * by + (z - az) * bz) / l2 : 0; t = Math.max(0, Math.min(1, t)); const d = Math.hypot(x - ax - t * bx, y - ay - t * by, z - az - t * bz); if (d < best) best = d; } return best; };
const rel3 = (A, B, rMin, keep) => { const o = []; for (const a of A) for (let i = 0; i + 2 < a.length; i += 3) { const r = Math.hypot(a[i], a[i + 1], a[i + 2]); if (r < rMin || (keep && !keep(a[i], a[i + 1], a[i + 2]))) continue; let b = Infinity; for (const c of B) b = Math.min(b, segD(a[i], a[i + 1], a[i + 2], c)); o.push(b / r); } return o.sort((x, y) => x - y); };
const q = (d, f) => d.length ? d[Math.min(d.length - 1, Math.floor(f * d.length))] : NaN;
let bad = 0;
console.log('场景'.padEnd(34) + '只算一次ms 换灯ms  线/点      漏(灯侧/对跖侧)  引擎→我 95%: 焦散线  边界线');
for (const s of scenes) {
  const [code, mode, els, Ds, fix = '0'] = s.split(/\s+/), el = +els, dist = +Ds, maxD = 80, dof = mode === 'column' || mode === 'lowitz' ? 2 : 1;
  let zeta = 0, theta = 0;
  if (mode === 'parry') zeta = -90; else if (mode === 'custom') [zeta, theta] = fix.split(',').map(Number); else if (mode === 'column') zeta = +fix; else if (mode === 'lowitz') theta = +fix;
  const fp = CR.parsePath(code), base = { n: 1.31, apexUp: 56, apexLo: 56, lang: 'zh', fp, el, dist, eye: 0, maxD, zeta, theta, lowitz: mode === 'lowitz' };
  const obs = run(dof === 2 ? 'obs2' : 'obs1', { ...base, seams: false, asym: false });          // 也把折射率 / 顶角设进引擎
  const Kc = SK.chainOf(fp, dof, mode === 'lowitz', zeta, theta), O = SK.makeOutline(Kc, dof), R = Kc.R;
  let t = Date.now(); O.bake(); const tBake = Date.now() - t;
  O.lamp((el + 1) * DEG, maxD / dist); t = Date.now(); const lines = O.lamp(el * DEG, maxD / dist), tLamp = Date.now() - t;
  const nPts = lines.reduce((a, l) => a + l.rho.length, 0);
  // (1) 漏水
  const [CH, CU, CV] = (process.env.COV || (dof === 2 ? '120,240,240' : '1440,2880,1')).split(',').map(Number), w = new Float64Array(15), sinS = Math.sin(el * DEG);
  const skies = [mkSky(el), mkSky(el + 180)], covs = skies.map(() => new Uint8Array(N * N)), leaks = [];
  for (let a = 0; a < CH; a++) { Kc.setSun((-90 + 180 * (a + 0.5) / CH) * DEG); for (let b = 0; b < CU; b++) for (let c = 0; c < CV; c++) { Kc.chainD(TWO * (b + 0.37) / CU, dof === 2 ? TWO * (c + 0.61) / CV : Kc.v0); if (!(R.M > 0)) continue; SK.warpPt(R.ch, R.sh, R.E[0], R.E[1], R.E[2], sinS, maxD / dist, w, 0); for (let k = 0; k < 2; k++) if (w[7 * k] > 0) for (let p = 0; p < 2; p++) { const id = skies[p](w[7 * k + 1], w[7 * k + 2], w[7 * k + 3]); if (id >= 0) covs[p][id] = 1; } } }
  for (let p = 0; p < 2; p++) {
    const idx = skies[p], cov = covs[p], wall0 = new Uint8Array(N * N);
    for (const l of lines) for (let i = 0; i + 5 < l.dir.length; i += 3) {
      const a = [l.dir[i], l.dir[i + 1], l.dir[i + 2]], b = [l.dir[i + 3], l.dir[i + 4], l.dir[i + 5]], n = Math.max(1, Math.min(4000, Math.ceil(Math.acos(Math.max(-1, Math.min(1, a[0] * b[0] + a[1] * b[1] + a[2] * b[2]))) / (0.03 * DEG))));
      for (let k = 0; k <= n; k++) { const tt = k / n, x = a[0] + tt * (b[0] - a[0]), y = a[1] + tt * (b[1] - a[1]), z = a[2] + tt * (b[2] - a[2]), ll = Math.hypot(x, y, z), id = idx(x / ll, y / ll, z / ll); if (id >= 0) wall0[id] = 1; }
    }
    const wall = dilate(wall0, TOL), inDisc = i => rad(i) < N / 2 - 2, near = i => rad(i) < N / 2 * 100 / 180;
    const BS = 8, NB = Math.ceil(N / BS), dB = new Int32Array(NB * NB).fill(-1), qu = [];
    for (let i = 0; i < N * N; i++) if (cov[i]) { const bi = ((i / N / BS) | 0) * NB + ((i % N) / BS | 0); if (dB[bi] < 0) { dB[bi] = 0; qu.push(bi); } }
    let best = -1, bestD = 0;
    for (let qi = 0; qi < qu.length; qi++) { const bi = qu[qi], bx = bi % NB, by = (bi / NB) | 0; for (const [dx, dy] of [[1, 0], [-1, 0], [0, 1], [0, -1]]) { const x = bx + dx, y = by + dy; if (x < 0 || y < 0 || x >= NB || y >= NB) continue; const bj = y * NB + x; if (dB[bj] >= 0) continue; dB[bj] = dB[bi] + 1; qu.push(bj); const px = Math.min(N - 1, x * BS + 4) + Math.min(N - 1, y * BS + 4) * N; if (inDisc(px) && near(px) && dB[bj] > bestD) { bestD = dB[bj]; best = px; } } }
    let rimCov = false; for (let i = 0; i < N * N && !rimCov; i++) if (cov[i] && rad(i) > N / 2 - 14) rimCov = true;
    const lab = new Uint8Array(N * N), stack = new Int32Array(N * N);
    let sp = 0, leak = 0;
    if (!rimCov) { stack[sp++] = 0; lab[0] = 1; }
    if (best >= 0 && bestD >= 12 && !lab[best]) { stack[sp++] = best; lab[best] = 1; }
    if (!sp) { leaks.push(null); continue; }
    while (sp) { const i = stack[--sp]; if (cov[i] && near(i)) leak++; const x = i % N; for (const j of [x > 0 ? i - 1 : -1, x < N - 1 ? i + 1 : -1, i - N, i + N]) if (j >= 0 && j < N * N && !lab[j] && !wall[j] && (!rimCov || inDisc(j))) { lab[j] = 1; stack[sp++] = j; } }
    leaks.push(leak);
  }
  // (2) 三维对账
  const pos = l => { const p = new Float64Array(l.dir.length); for (let i = 0; i < l.rho.length; i++) { const r = dist * l.rho[i]; p[3 * i] = r * l.dir[3 * i]; p[3 * i + 1] = r * l.dir[3 * i + 1]; p[3 * i + 2] = r * l.dir[3 * i + 2]; } return p; };
  const of = c => lines.filter(l => l.cls === c).map(pos);
  const mine = of(dof === 2 ? 'A' : 'F'), eng = [...obs.ridge, ...obs.ridgeInf].map(g => g.p);      // ridgeInf = 被截断距离切断的那些段 (仍在截断距离以内)
  // 截断距离 = 离灯的距离 (晕面网格、边界线、我的线); 引擎的观测者焦散线却按离眼截断: 两个球里面的部分才比 (截断边附近引擎线的端点疏密不一)
  const er = el * DEG, Lx = dist * Math.cos(er), Lz = dist * Math.sin(er), inLamp = (x, y, z) => Math.hypot(x - Lx, y, z - Lz) < 0.97 * maxD && Math.hypot(x, y, z) < 0.97 * maxD;
  const dC = eng.length ? (mine.length ? q(rel3(eng, mine, 0.05 * dist, inLamp), 0.95) : Infinity) : NaN;
  let dB1 = NaN;
  if (dof === 1) { const b = run('bdry1', base), eb = [...b.entry, ...b.mirror, ...b.tir].map(c => c.p || c).filter(p => p.length >= 6), mm = of('M'); if (eb.length && mm.length) dB1 = q(rel3(eb, mm, 0.05 * dist, inLamp), 0.95); }
  const ok = !O.degenerate && !O.timedOut && leaks.every(x => !x) && !(dC > 1e-3) && !(dB1 > 1e-3);
  if (!ok) bad++;
  const e = x => x === x ? x.toExponential(1) : '-';
  console.log((ok ? '  ' : '✗ ') + s.padEnd(34) + String(tBake).padStart(8) + String(tLamp).padStart(8) + `  ${lines.length}/${nPts}`.padEnd(12) + leaks.map(x => x === null ? '无种子' : x).join(' / ').padStart(14) + e(dC).padStart(18) + e(dB1).padStart(9) + (O.degenerate ? '  退化' : '') + (O.timedOut ? '  超出上限' : ''));
}
console.log(`${scenes.length} 个场景: 不合格 ${bad} 个`);
if (strict && bad) process.exit(1);
