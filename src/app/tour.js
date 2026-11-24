// 新手引导 (教程): 访客第一次进来自动开始, 一步步带着把工具用一遍; 顶栏「教程」随时重开.
//   画面: 一块镂空 (聚光灯) 圈出当前讲的那块界面, 其余压暗; 旁边一张卡片先说它管什么事、再说怎么用,
//         并给一件「动手试试」的小事. 压暗层不拦鼠标 —— 页面一直是活的, 访客照着做, 做到了卡片上自动打勾.
//   场景: 点「开始」时把当前设置存起来, 换成一个简单的例子 (板晶 3-5, 路灯幻日), 这样每一步说的都对得上;
//         结束 (或中途关掉) 时布局总是换回原样, 场景由访客选: 留着 / 换回原来的设置. 途中刷新页面也会换回 (main.js loadState).
//   文字在 tourtext.js; 这里只有步骤表、摆位与流程.
import { t } from './i18n.js';

const SEEN = 'divergent-light-halo.tour';        // 看过引导了 (只用来决定要不要自动开始)
const PAD = 6;                                    // 镂空比目标各边多出来的像素
const clamp = (x, a, b) => Math.max(a, Math.min(b, x));

// 步骤: id → 文字 tour.<id>.*; el = 圈出哪些元素 (取看得见的那些的并集); need = 先让它们看得见 (main.js 的 tourShow);
//       done(api, base) = 「动手试试」做到了没有 (base = 进这一步时各事件计数的值); cover = 卡片可以压在视图上;
//       far = 卡片宁可放到屏幕对面 (目标周围的东西这一步也要看); elNarrow = 窄屏 (页签布局) 上改圈这些
const STEPS = [
  { id: 'welcome', wide: true },
  { id: 'view3d', el: ['#pane3d'], need: { view: '3d' }, done: (a, b) => a.ev.orbit > b.orbit },
  { id: 'sky', el: ['#paneSky'], need: { view: 'sky' }, done: (a, b) => a.ev.sky > b.sky },
  { id: 'lamp', el: ['#stepLamp'], need: { setup: true }, done: a => a.S.elev >= 18 },
  { id: 'path', el: ['#stepPath'], need: { setup: true, crystal: false }, done: a => a.faces().includes('1-3') },
  { id: 'crystal', el: ['#crystalDet'], need: { setup: true, crystal: true }, far: true, done: (a, b) => a.ev.crystal > b.crystal },
  { id: 'orient', el: ['#stepOrient'], need: { setup: true }, done: a => a.S.mode === 'column' },
  { id: 'presets', el: ['#btnPresets', '#presetsPop'], need: { setup: true }, done: (a, b) => a.ev.preset > b.preset },
  { id: 'layers', el: ['#layers'], elNarrow: ['#layers [data-ly="caustic"]'], need: { rt: 'layers', view: 'sky' }, done: a => !!a.S.lay.caustic },
  { id: 'colour', el: ['#layers [data-ly="surf"]', '#layers .color-mode'], need: { rt: 'layers' }, done: a => a.S.lay.surfA <= 70 },
  { id: 'tools', el: ['#read .rt-page[data-page="probe"]'], need: { rt: 'probe' }, done: a => !!a.S.shell.on },
  { id: 'results', el: ['#read .rt-page[data-page="res"]'], need: { rt: 'res' } },
  { id: 'more', el: ['#more'], need: { setup: true, more: true } },
  { id: 'bar', el: ['#status', '#langSeg', '#btnTour', '#btnGlossary', '#btnExport', '#exportMenu'], cover: true },
  { id: 'done', wide: true },
];
const LAST = STEPS.length - 1, NSTEP = STEPS.length - 2;      // 计数不含欢迎页与结束页

// "场景" 键: 引导会改、结束时由访客决定留不留的那些. 布局键: 引导借用的界面布局, 结束时总是换回原样. 语言不动.
//   (底图对比 bg 不在其中: 引导里只是先把它关掉, 结束时总是换回原样)
const SCENE_KEYS = ['elev', 'dist', 'eye', 'paths', 'mode', 'zeta', 'theta', 'colZeta', 'lowTheta', 'surf2', 'n', 'apexUp', 'apexLo', 'q', 'maxDist', 'pyr', 'lay', 'cone', 'shell', 'sky'];
const LAYOUT_KEYS = ['panel', 'rt', 'view', 'single', 'crystalOpen'];
// 两份设置是不是同一个场景. 球壳的 κ 与 r 互为主从 (另一个随灯距回填), 只比访客定的那个
const sceneSig = s => JSON.stringify(SCENE_KEYS.map(k => (k === 'shell'
  ? { ...s.shell, r: s.shell.master === 'r' ? s.shell.r : 0, kappa: s.shell.master === 'r' ? 0 : s.shell.kappa } : s[k])));

export function tourSeen() {
  try { return localStorage.getItem(SEEN) !== null; } catch (e) { return true; }      // 存不了就别每次都弹
}

export function createTour(api) {
  let root = null, hole, card, head, elCount, elTitle, elBody, elTry, elTryLab, elTryText, elNote, bX, bSkip, bAlt, bBack, bNext, elProg;
  let open = false, started = false, i = 0, raf = 0, base = {}, doneNow = false, resume = -1;
  let snap = null, lay0 = null, custom = false;
  let pick = -1, manual = null, lastHole = '', lastCard = '', moveT = 0;

  function build() {
    if (root) return;
    root = document.createElement('div');
    root.className = 'tour';
    root.hidden = true;
    root.innerHTML = '<div class="tour-hole none"></div>'
      + '<div class="tour-card" role="dialog" aria-labelledby="tourTitle">'
      + '<div class="tour-head"><span class="tour-count"></span><span class="grow"></span><button class="tour-x" type="button">✕</button></div>'
      + '<h3 id="tourTitle"></h3><div class="tour-body"></div>'
      + '<div class="tour-try" hidden><i class="tick">✓</i><div><small></small><span></span></div></div>'
      + '<p class="tour-note" hidden></p>'
      + '<div class="tour-nav"><button class="link tour-skip" type="button"></button><span class="grow"></span>'
      + '<button class="btn small tour-alt" type="button" hidden></button><button class="btn small tour-back" type="button"></button><button class="btn small primary tour-next" type="button"></button></div>'
      + '<div class="tour-prog"><i></i></div></div>';
    document.body.appendChild(root);
    const q = s => root.querySelector(s);
    hole = q('.tour-hole'); card = q('.tour-card'); head = q('.tour-head');
    elCount = q('.tour-count'); elTitle = q('h3'); elBody = q('.tour-body');
    elTry = q('.tour-try'); elTryLab = q('.tour-try small'); elTryText = q('.tour-try span'); elNote = q('.tour-note');
    bX = q('.tour-x'); bSkip = q('.tour-skip'); bAlt = q('.tour-alt'); bBack = q('.tour-back'); bNext = q('.tour-next'); elProg = q('.tour-prog i');

    bNext.addEventListener('click', () => {
      if (i === LAST) { finish(false); return; }
      if (i === 0 && !started) begin();
      go(i + 1);
    });
    bBack.addEventListener('click', () => { if (i === LAST && resume >= 0) { const r = resume; resume = -1; go(r); } else go(i - 1); });
    bAlt.addEventListener('click', () => finish(true));
    bSkip.addEventListener('click', requestClose);
    bX.addEventListener('click', requestClose);
    window.addEventListener('keydown', e => {
      if (!open || e.key !== 'Escape' || document.querySelector('dialog[open]')) return;
      e.preventDefault(); requestClose();
    });
    // 卡片挡住了想看的东西: 按住它的顶条拖开 (只对这一步有效)
    head.addEventListener('pointerdown', e => {
      if (e.target.closest('button') || api.narrow()) return;
      const r = card.getBoundingClientRect(), dx = e.clientX - r.left, dy = e.clientY - r.top;
      head.setPointerCapture(e.pointerId);
      const mv = ev => { manual = { x: ev.clientX - dx, y: ev.clientY - dy }; };
      const up = () => { head.removeEventListener('pointermove', mv); head.removeEventListener('pointerup', up); head.removeEventListener('pointercancel', up); };
      head.addEventListener('pointermove', mv); head.addEventListener('pointerup', up); head.addEventListener('pointercancel', up);
    });
  }

  const elsOf = st => (api.narrow() && st.elNarrow) || st.el || [];

  // 引导里场景变了没有 (结束页据此给 "换回" 的选择). custom: 访客开始前有自己的设置 (不是默认场景)
  const changed = () => started && sceneSig(api.get()) !== sceneSig(snap);

  function paintTry() {
    elTry.classList.toggle('done', doneNow);
    elTryLab.textContent = t(doneNow ? 'tour.done' : 'tour.try');
    bNext.classList.toggle('go', doneNow);
  }

  function render() {
    const st = STEPS[i], first = i === 0, last = i === LAST, ask = last && changed();
    card.classList.toggle('wide', !!st.wide);
    elCount.hidden = first || last;
    elCount.textContent = t('tour.count', { i, n: NSTEP });
    elTitle.textContent = t(`tour.${st.id}.t`);
    elBody.innerHTML = t(`tour.${st.id}.b`);
    const tk = `tour.${st.id}.try`, hasTry = t(tk) !== tk;
    elTry.hidden = !hasTry;
    if (hasTry) elTryText.innerHTML = t(tk);
    paintTry();
    const note = first && custom ? t('tour.welcome.note') : ask && custom ? t('tour.done.ask') : '';
    elNote.hidden = !note; elNote.textContent = note;
    bSkip.hidden = last; bSkip.textContent = t('tour.skip');
    bBack.hidden = first; bBack.textContent = t('tour.back');
    bAlt.hidden = !ask; bAlt.textContent = t(custom ? 'tour.restore' : 'tour.reset');
    bNext.textContent = first ? t('tour.start') : last ? t(ask ? 'tour.keep' : 'tour.finish') : t('tour.next');
    elProg.style.width = (100 * i / LAST) + '%';
    bX.title = t('tour.close'); bX.setAttribute('aria-label', t('tour.close'));
  }

  function go(k) {
    i = clamp(k, 0, LAST);
    const st = STEPS[i];
    api.show(st.need || {});
    base = { ...api.ev }; doneNow = false; pick = -1; manual = null;
    render();
    // 目标在可滚动的侧栏里: 滚到看得见 (等布局落定). 窄屏上卡片占掉下半屏, 把目标滚到最上面
    requestAnimationFrame(() => {
      for (const sel of elsOf(st)) { const e = document.querySelector(sel); if (e && e.getClientRects().length) { e.scrollIntoView({ block: api.narrow() ? 'start' : 'nearest' }); break; } }
    });
    hole.classList.add('moving'); card.classList.add('moving');
    clearTimeout(moveT);
    moveT = setTimeout(() => { hole.classList.remove('moving'); card.classList.remove('moving'); }, 450);
    bNext.focus({ preventScroll: true });
  }

  // 点「开始」: 存下现在的设置 (另存一份到本机, 途中刷新 / 关页面也能换回), 换成引导用的例子
  function begin() {
    snap = api.get(); lay0 = api.layout();
    custom = sceneSig(snap) !== sceneSig(api.defaults());
    started = true;
    try { localStorage.setItem(api.pretourKey, JSON.stringify(snap)); } catch (e) { /* 存不了就算了 */ }
    api.set(api.tourScene());
  }

  // 中途关: 访客有自己的设置、而引导已经把场景换掉了 → 先到最后一页问一句 留 / 换回; 否则直接关 (留在现在的场景)
  function requestClose() {
    if (i !== LAST && custom && changed()) { resume = i; go(LAST); } else finish(false);
  }

  function finish(restore) {
    if (!open) return;
    open = false; cancelAnimationFrame(raf); clearTimeout(moveT);
    root.hidden = true;
    document.getElementById('app').classList.remove('tour-on');
    if (started) {
      const next = restore ? structuredClone(snap) : api.get();
      for (const k of LAYOUT_KEYS) next[k] = snap[k];        // 引导借用的布局总是换回原样
      next.bg = structuredClone(snap.bg);                    // 底图对比引导里只是先关掉, 不算访客的改动
      api.set(next);
    }
    api.show(lay0 || {});
    try { localStorage.removeItem(api.pretourKey); } catch (e) { /* */ }
    // 顶栏「教程」按钮闪几下: 以后从这里重开
    const b = document.getElementById('btnTour');
    if (b) { b.classList.remove('nudge'); void b.offsetWidth; b.classList.add('nudge'); }
  }

  // 目标的包围盒 (视口坐标): 各元素看得见的部分的并集; 在可滚动侧栏里的先裁到侧栏的可见区
  function targetRect(st) {
    let x0 = Infinity, y0 = Infinity, x1 = -Infinity, y1 = -Infinity;
    for (const sel of elsOf(st)) for (const e of document.querySelectorAll(sel)) {
      const r = e.getBoundingClientRect();
      if (r.width < 1 || r.height < 1) continue;                               // 隐藏着
      let a = r.left, b = r.top, c = r.right, d = r.bottom;
      const sc = e.closest('.panel');
      if (sc && sc !== e) { const p = sc.getBoundingClientRect(); a = Math.max(a, p.left); b = Math.max(b, p.top); c = Math.min(c, p.right); d = Math.min(d, p.bottom); }
      if (c - a < 1 || d - b < 1) continue;
      x0 = Math.min(x0, a); y0 = Math.min(y0, b); x1 = Math.max(x1, c); y1 = Math.max(y1, d);
    }
    x0 = Math.max(0, x0); y0 = Math.max(0, y0); x1 = Math.min(innerWidth, x1); y1 = Math.min(innerHeight, y1);
    return x1 - x0 > 1 && y1 - y0 > 1 ? { x: x0, y: y0, w: x1 - x0, h: y1 - y0 } : null;
  }

  // 卡片放哪: 候选 = 贴着目标的四边 + 屏幕左右两侧 (压在侧栏上); 尽量不盖目标 (权重 30), 也尽量不盖两个视图 (权重 3,
  //   访客要看着视图跟着变), 其次才看离目标近不近. 换位有迟滞, 免得目标稍一变动卡片就来回跳.
  function bestSpot(R, cw, ch, st) {
    const vw = innerWidth, vh = innerHeight, m = 12;
    const cx = x => clamp(x, 6, vw - cw - 6), cy = y => clamp(y, 6, vh - ch - 6);
    const cands = [
      [R.x, R.y + R.h + m, 0.00], [R.x + R.w - cw, R.y + R.h + m, 0.01],           // 下 (左对齐 / 右对齐)
      [R.x, R.y - ch - m, 0.02], [R.x + R.w - cw, R.y - ch - m, 0.03],             // 上
      [R.x + R.w + m, R.y, 0.04], [R.x - cw - m, R.y, 0.05],                       // 右 / 左
      [6, R.y, 0.20], [vw - cw - 6, R.y, 0.22], [6, vh, 0.25], [vw - cw - 6, vh, 0.27],
    ].map((c, k) => [cx(c[0]), cy(c[1]), k >= 6 && st.far ? c[2] - 0.3 : c[2]]);      // far: 这一步宁可把卡片放到对面去 (别挡住目标周围)
    // 盖住了多少: 重叠面积 ÷ 两者中小的那个的面积 (目标很小时, 整个盖住它也只占卡片的一点点 —— 那同样不行)
    const ov = (x, y, B) => (B ? Math.max(0, Math.min(x + cw, B.x + B.w) - Math.max(x, B.x)) * Math.max(0, Math.min(y + ch, B.y + B.h) - Math.max(y, B.y)) / Math.min(cw * ch, B.w * B.h) : 0);
    const ve = document.getElementById('views'), vr = !st.cover && ve && ve.getClientRects().length ? ve.getBoundingClientRect() : null;
    const V = vr ? { x: vr.left, y: vr.top, w: vr.width, h: vr.height } : null;
    const score = c => { const a = ov(c[0], c[1], R), b = ov(c[0], c[1], V); return 30 * Math.max(0, a - 0.05) + 3 * Math.max(0, b - 0.05) + 0.4 * (a + b) + c[2]; };
    let bi = 0, bs = Infinity;
    cands.forEach((c, k) => { const s = score(c); if (s < bs - 1e-9) { bs = s; bi = k; } });
    if (pick >= 0 && score(cands[pick]) <= bs + 0.15) bi = pick;
    pick = bi;
    return cands[bi];
  }

  function layout() {
    const st = STEPS[i], vw = innerWidth, vh = innerHeight;
    const R = st.el ? targetRect(st) : null;
    // 镂空: 没有目标的页 (欢迎 / 结束) 整屏压暗; 有目标但此刻看不见 (访客自己切走了) 就不压暗
    const hs = R ? [R.x - PAD, R.y - PAD, R.w + 2 * PAD, R.h + 2 * PAD].map(Math.round).join(',') : st.el ? 'lost' : 'none';
    if (hs !== lastHole) {
      lastHole = hs;
      hole.classList.toggle('none', hs === 'none'); hole.classList.toggle('lost', hs === 'lost');
      const v = R ? hs.split(',') : null;
      Object.assign(hole.style, R ? { left: v[0] + 'px', top: v[1] + 'px', width: v[2] + 'px', height: v[3] + 'px' } : { left: '50%', top: '50%', width: '0px', height: '0px' });
    }
    const cw = card.offsetWidth, ch = card.offsetHeight;
    let x, y;
    if (api.narrow()) {                                        // 窄屏: 卡片横贯, 贴底或贴顶 (页签下面) —— 哪边盖住目标少用哪边, 一样就贴底
      const top = 94, bot = vh - ch - 8, cut = y0 => (R ? Math.max(0, Math.min(y0 + ch, R.y + R.h) - Math.max(y0, R.y)) : 0);
      x = 8; y = !st.el ? (vh - ch) / 2 : cut(top) < cut(bot) - 8 ? top : bot;
    } else if (manual) { x = manual.x; y = manual.y; }
    else if (!R) { x = (vw - cw) / 2; y = (vh - ch) / 2 - 16; }
    else [x, y] = bestSpot(R, cw, ch, st);
    x = Math.round(clamp(x, 6, Math.max(6, vw - cw - 6))); y = Math.round(clamp(y, 6, Math.max(6, vh - ch - 6)));
    const cs = x + ',' + y;
    if (cs !== lastCard) { lastCard = cs; card.style.left = x + 'px'; card.style.top = y + 'px'; }
  }

  function frame() {
    if (!open) return;
    raf = requestAnimationFrame(frame);
    const st = STEPS[i];
    if (st.done && !doneNow && started && st.done(api, base)) { doneNow = true; paintTry(); }
    layout();
  }

  return {
    isOpen: () => open,
    relang() { if (open) render(); },
    start() {
      build();
      if (open) return;
      open = true; started = false; resume = -1;
      snap = api.get(); lay0 = api.layout();
      custom = sceneSig(snap) !== sceneSig(api.defaults());
      try { localStorage.setItem(SEEN, '1'); } catch (e) { /* */ }
      lastHole = lastCard = '';
      root.hidden = false;
      document.getElementById('app').classList.add('tour-on');
      go(0);
      layout();
      raf = requestAnimationFrame(frame);
    },
  };
}
