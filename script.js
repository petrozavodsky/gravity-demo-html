'use strict';

/* ============================================================
   1. МОДЕЛЬ И ФИЗИКА
   Все тела — точки с массой m, положением (x,y), скоростью (vX,vY).
   Силы: закон всемирного тяготения Ньютона
        F = G * m1 * m2 / (r^2 + eps^2)
   Направление — вдоль линии центров; ускорение a = F/m.
   Интегратор: leapfrog kick-drift-kick (симплектический Эйлер),
   с подшагами. Сохраняет энергию лучше, чем Эйлер-Явная схема.
   Слияния: неупругие, импульс сохраняется, масса складывается.
   ============================================================ */

const bodies = [];          // массив тел
let G = 2000;               // гравитационная постоянная (пиксели/сек)
let softening = 2;          // регуляризация eps, убирает сингулярность при r->0
let timeScale = 1;          // множитель скорости симуляции
let substeps = 8;           // подшагов на кадр
let paused = false;
let collisionsOn = true;
let nbodyOn = true;         // учитывать ли притяжение между планетами
let fixedStarsOn = true;    // замораживать ли звёзды (для устойчивых систем)
let trailsOn = true;
let showVel = false;        // вектора скорости
let showAcc = false;        // вектора ускорения
let simTime = 0;            // модельное время, сек

const PALETTE = ['#8ecae6', '#95d5b2', '#f4a261', '#e76f51', '#c77dff',
                 '#ffd166', '#90e0ef', '#b5838d', '#a3b18a', '#ffafcc'];
let colorIdx = 0;
function nextColor() { return PALETTE[colorIdx++ % PALETTE.length]; }

let nextId = 1;

/**
 * Создаёт тело.
 * m — масса; r — радиус для отрисовки; isStar — центральное светящееся тело.
 * Скорость задаётся в мировых координатах (пиксели/сек).
 */
function addBody(o) {
  const b = {
    id: nextId++,
    x: o.x, y: o.y,
    vx: o.vx || 0, vy: o.vy || 0,
    ax: 0, ay: 0,
    m: o.m,
    r: o.r,
    color: o.color || '#ffd166',
    isStar: !!o.isStar,
    fixed: !!o.fixed,
    trail: [],
    flash: 0,            // подсветка при слиянии
  };
  bodies.push(b);
  return b;
}

/* --- Ускорения -------------------------------------------------- */
/* Считаем ускорения всех тел в текущей конфигурации.
   O(N^2) по парам — для демо (десятки тел) этого достаточно. */
function computeAccelerations() {
  const n = bodies.length;
  for (let i = 0; i < n; i++) { bodies[i].ax = 0; bodies[i].ay = 0; }

  const eps2 = softening * softening;
  for (let i = 0; i < n; i++) {
    const a = bodies[i];
    for (let j = i + 1; j < n; j++) {
      const b = bodies[j];

      // Планета-планета: отключаемо, чтобы центральная звезда доминировала
      if (!nbodyOn && (a.isStar === false && b.isStar === false)) continue;

      const dx = b.x - a.x, dy = b.y - a.y;
      const d2 = dx * dx + dy * dy + eps2;   // регуляризация
      const invD = 1 / Math.sqrt(d2);
      // F/m = G * m_other / r^2  (закон Ньютона + 2-й закон Ньютона)
      const f = G * invD / d2;              // = G / (r^2 * r)
      const fx = f * dx, fy = f * dy;

      a.ax += fx * b.m;  a.ay += fy * b.m;
      b.ax -= fx * a.m;  b.ay -= fy * a.m;
    }
  }
}

/** Круговая орбита вокруг masses M на расстоянии rr: v = sqrt(G*M/rr). */
function circularSpeed(M, rr) {
  return Math.sqrt(G * M / rr);
}

/**Impulse-сохраняющее слияние: p = m1v1 + m2v2, новая масса m1+m2. */
function mergeInto(target, other) {
  const M = target.m + other.m;
  target.x = (target.x * target.m + other.x * other.m) / M;
  target.y = (target.y * target.m + other.y * other.m) / M;
  target.vx = (target.vx * target.m + other.vx * other.m) / M;
  target.vy = (target.vy * target.m + other.vy * other.m) / M;
  target.m = M;
  target.r = Math.sqrt(target.r * target.r + other.r * other.r); // площадь
  target.flash = 1;
}

/* --- Столкновения ----------------------------------------------- */
function handleCollisions() {
  if (!collisionsOn) return;
  for (let i = 0; i < bodies.length; i++) {
    for (let j = i + 1; j < bodies.length; j++) {
      const a = bodies[i], b = bodies[j];
      const dx = b.x - a.x, dy = b.y - a.y;
      const rr = a.r + b.r;
      if (dx * dx + dy * dy < rr * rr) {
        // более массивное тело поглощает меньшее (импульс сохраняется)
        const big = a.m >= b.m ? a : b;
        const small = a.m >= b.m ? b : a;
        mergeInto(big, small);
        bodies.splice(bodies.indexOf(small), 1);
        j--; // индекс сдвинулся
      }
    }
  }
}

/** Один шаг интегрирования длительности dt (kick-drift-kick). */
function stepPhysics(dt) {
  computeAccelerations();
  for (const b of bodies) {
    if (b.fixed) continue;
    b.vx += b.ax * dt * 0.5;   // half kick
    b.vy += b.ay * dt * 0.5;
  }
  for (const b of bodies) {
    if (b.fixed) continue;
    b.x += b.vx * dt;          // drift
    b.y += b.vy * dt;
  }
  computeAccelerations();
  for (const b of bodies) {
    if (b.fixed) continue;
    b.vx += b.ax * dt * 0.5;   // half kick
    b.vy += b.ay * dt * 0.5;
  }
  simTime += dt;
}

/* --- Энергия (для контроля корректности интегратора) ----------- */
function totalEnergy() {
  let KE = 0, PE = 0;
  const eps2 = softening * softening;
  for (let i = 0; i < bodies.length; i++) {
    const a = bodies[i];
    if (!a.fixed) KE += 0.5 * a.m * (a.vx * a.vx + a.vy * a.vy);
    for (let j = i + 1; j < bodies.length; j++) {
      const b = bodies[j];
      const dx = b.x - a.x, dy = b.y - a.y;
      const d = Math.sqrt(dx * dx + dy * dy + eps2);
      if (!nbodyOn && !a.isStar && !b.isStar) continue;
      PE -= G * a.m * b.m / d;
    }
  }
  return KE + PE;
}

/* --- Хвосты ----------------------------------------------------- */
const TRAIL_MAX = 420;
function pushTrails() {
  for (const b of bodies) {
    if (!trailsOn) { if (b.trail.length) b.trail.length = 0; continue; }
    b.trail.push(b.x, b.y);           // плоский массив: x,y,x,y...
    if (b.trail.length > TRAIL_MAX * 2) b.trail.splice(0, b.trail.length - TRAIL_MAX * 2);
  }
}

/* ============================================================
   2. КАМЕРА И ПРЕСЕТЫ
   ============================================================ */

const cam = { x: 0, y: 0, zoom: 1 };

/** Мировые координаты -> экранные (учёт DPR не нужен: контекст масштабирован). */
function w2sX(x) { return (x - cam.x) * cam.zoom + W / 2; }
function w2sY(y) { return (y - cam.y) * cam.zoom + H / 2; }
function s2wX(x) { return (x - W / 2) / cam.zoom + cam.x; }
function s2wY(y) { return (y - H / 2) / cam.zoom + cam.y; }

function starRadius(m) { return Math.cbrt(m) * 1.5; }
function planetMass(r, dens) { return dens * Math.PI * r * r; }

/** Главный объект-звезда (для орбит и пресетов). */
function mainStar() {
  for (const b of bodies) if (b.isStar) return b;
  return null;
}

function clearBodies() {
  bodies.length = 0;
  colorIdx = 0;
}

/** Планета на круговой орбите: v = sqrt(G*M/r), перпендикулярно радиусу. */
function spawnOrbitPlanet(px, py) {
  const s = mainStar();
  const r = parseFloat(el.size.value);
  const dens = parseFloat(el.dens.value);
  const rr = Math.hypot(px - (s ? s.x : 0), py - (s ? s.y : 0));
  if (!s || rr < 5) return null;
  const dir = parseInt(el.odir.value, 10);
  // перпендикуляр к радиусу: (-dy, dx) / rr, знак задаёт направление
  const ux = -(py - s.y) / rr * dir, uy = (px - s.x) / rr * dir;
  const v = circularSpeed(s.m, rr);
  return addBody({
    x: px, y: py, vx: ux * v, vy: uy * v,
    m: planetMass(r, dens), r, color: nextColor(), isStar: false,
  });
}

/** Свободная постановка (режим перетаскивания): скорость задаёт пользователь. */
function spawnFree(px, py, vx, vy) {
  const isStar = el.btype.value === 'star';
  if (isStar) {
    const m = parseFloat(el.starmass.value);
    return addBody({ x: px, y: py, vx, vy, m, r: starRadius(m), color: m > 9000 ? '#fff6cf' : '#ffd166', isStar: true });
  }
  const r = parseFloat(el.size.value);
  return addBody({ x: px, y: py, vx, vy, m: planetMass(r, parseFloat(el.dens.value)), r, color: nextColor(), isStar: false });
}

/* --- Пресеты ---------------------------------------------------- */
function loadPreset(name) {
  clearBodies();
  cam.x = 0; cam.y = 0; cam.zoom = 1;
  simTime = 0;

  const sm = parseFloat(el.starmass.value);
  const star = addBody({ x: 0, y: 0, m: sm, r: starRadius(sm), color: sm > 9000 ? '#fff6cf' : '#ffd166', isStar: true });

  if (name === 'solar') {
    star.fixed = fixedStarsOn;
    // Несколько планет на круговых орбитах с географической (×2) дистанцией.
    // Массы малы (≤0.7% массы звезды), интервалы велики — выполняется критерий
    // Хилла устойчивости (Δ ≥ 2√3·R_H для соседних пар), поэтому система живёт долго.
    const rr = [140, 280, 560, 1120];
    const mm = [6, 10, 14, 20];
    const ang0 = [0.5, 2.4, 4.1, 5.7];
    for (let i = 0; i < rr.length; i++) {
      const ang = ang0[i];
      const x = Math.cos(ang) * rr[i], y = Math.sin(ang) * rr[i];
      const v = circularSpeed(star.m, rr[i]);
      addBody({
        x, y, vx: -Math.sin(ang) * v, vy: Math.cos(ang) * v,
        m: mm[i], r: 5 + i * 3,
        color: PALETTE[i % PALETTE.length],
      });
    }
    colorIdx = 4;
    // камера: вписать внешнюю орбиту (r=1120) с запасом
    cam.zoom = Math.min(12, Math.max(0.08, Math.min(W, H) / (2.4 * rr[rr.length - 1])));
  }
  else if (name === 'binary') {
    // Двойная звезда: два тела вращаются вокруг общего центра масс.
    // Для круговых орбит равнонацеленной пары: v = sqrt(G*m/(2d)), d — половина расстояния.
    const m = 2000;
    const d = 110;                       // полуось
    const v = Math.sqrt(G * m / (2 * d));
    bodies.length = 0;
    addBody({ x: -d, y: 0, vx: 0, vy: -v, m, r: starRadius(m), color: '#ffd166', isStar: true });
    addBody({ x: d, y: 0, vx: 0, vy: v, m, r: starRadius(m), color: '#ff9f6e', isStar: true });
    // пара планет по внешним орбитам
    for (const rr of [340, 480]) {
      const vv = circularSpeed(2 * m, rr);
      addBody({ x: rr, y: 0, vx: 0, vy: vv, m: planetMass(6, 0.6), r: 6, color: '#8ecae6' });
    }
  }
  else if (name === 'chaos') {
    // Три звезды: v ≈ sqrt(G*m/(sqrt(3)*R)) — характерная скорость устойчивой конфигурации Лагранжа
    const m = 1600;
    const R = 120;                        // радиус окружности, на которой стоят звёзды
    const v = Math.sqrt(G * m / (Math.sqrt(3) * R));
    bodies.length = 0;
    for (let k = 0; k < 3; k++) {
      const ang = k * 2 * Math.PI / 3;
      addBody({
        x: Math.cos(ang) * R, y: Math.sin(ang) * R,
        vx: -Math.sin(ang) * v, vy: Math.cos(ang) * v,
        m, r: starRadius(m), color: ['#ffd166', '#7fb4ff', '#ff8fa3'][k], isStar: true,
      });
    }
  }
  // 'empty' — только звезда
  applyFixed();
  lastPreset = name;
}

let lastPreset = 'solar';

/** cbFixed: закрепляет звёзды, стоящие в центре сцены (near origin). */
function applyFixed() {
  const on = el.cbFixed.checked;
  for (const b of bodies) {
    if (b.isStar) b.fixed = on && Math.hypot(b.x, b.y) < 60;
  }
}

/* ============================================================
   3. РЕНДЕРИНГ
   ============================================================ */

const canvas = document.getElementById('c');
const ctx = canvas.getContext('2d');
let W = 0, H = 0, DPR = 1;
const starsBg = [];   // фоновые звёзды (экранно-независимые, генерятся один раз)

function resize() {
  DPR = Math.min(window.devicePixelRatio || 1, 2);
  W = window.innerWidth - 300;
  H = window.innerHeight;
  canvas.width = Math.round(W * DPR);
  canvas.height = Math.round(H * DPR);
  canvas.style.width = W + 'px';
  canvas.style.height = H + 'px';
  ctx.setTransform(DPR, 0, 0, DPR, 0, 0);
  if (!starsBg.length) {
    for (let i = 0; i < 160; i++) {
      starsBg.push({ x: Math.random() * 2000 - 1000, y: Math.random() * 2000 - 1000,
                     r: Math.random() * 1.3 + 0.3, a: Math.random() * 0.5 + 0.15 });
    }
  }
}

function drawBackground() {
  ctx.fillStyle = '#05070d';
  ctx.fillRect(0, 0, W, H);
  ctx.save();
  ctx.translate(w2sX(0), w2sY(0));
  ctx.scale(cam.zoom, cam.zoom);
  for (const s of starsBg) {
    ctx.globalAlpha = s.a;
    ctx.fillStyle = '#9db4d8';
    ctx.beginPath();
    ctx.arc(s.x, s.y, s.r / cam.zoom + 0.2, 0, 6.2832);
    ctx.fill();
  }
  ctx.restore();
  ctx.globalAlpha = 1;
}

function drawTrail(b) {
  const t = b.trail;
  if (t.length < 6) return;
  ctx.beginPath();
  ctx.moveTo(w2sX(t[0]), w2sY(t[1]));
  for (let i = 2; i < t.length; i += 2) ctx.lineTo(w2sX(t[i]), w2sY(t[i + 1]));
  ctx.strokeStyle = b.color;
  ctx.globalAlpha = 0.35;
  ctx.lineWidth = Math.max(0.6, 1.1 * cam.zoom * 0.4);
  ctx.stroke();
  ctx.globalAlpha = 1;
}

function drawBody(b) {
  const x = w2sX(b.x), y = w2sY(b.y);
  const r = Math.max(1.2, b.r * cam.zoom);
  if (b.isStar) {
    // свечение
    const g = ctx.createRadialGradient(x, y, r * 0.2, x, y, r * 3.2);
    g.addColorStop(0, b.color);
    g.addColorStop(0.35, b.color + '55');
    g.addColorStop(1, 'transparent');
    ctx.fillStyle = g;
    ctx.beginPath(); ctx.arc(x, y, r * 3.2, 0, 6.2832); ctx.fill();
    ctx.fillStyle = b.color;
  } else {
    ctx.fillStyle = b.color;
  }
  ctx.beginPath(); ctx.arc(x, y, r, 0, 6.2832); ctx.fill();

  if (b.flash > 0) {
    ctx.globalAlpha = b.flash;
    ctx.strokeStyle = '#ffffff';
    ctx.lineWidth = 2;
    ctx.beginPath(); ctx.arc(x, y, r + 4 + (1 - b.flash) * 14, 0, 6.2832); ctx.stroke();
    ctx.globalAlpha = 1;
    b.flash -= 0.04;
    if (b.flash < 0) b.flash = 0;
  }
  // отметка закреплённого тела
  if (b.fixed) {
    ctx.strokeStyle = '#5f7396';
    ctx.setLineDash([3, 3]);
    ctx.lineWidth = 1;
    ctx.beginPath(); ctx.arc(x, y, r + 5, 0, 6.2832); ctx.stroke();
    ctx.setLineDash([]);
  }
}

function drawArrows(b, x, y) {
  if (showVel) {
    ctx.strokeStyle = '#7fd4ff'; ctx.lineWidth = 1.5;
    ctx.beginPath(); ctx.moveTo(x, y);
    ctx.lineTo(x + b.vx * 0.25 * cam.zoom, y + b.vy * 0.25 * cam.zoom); ctx.stroke();
  }
  if (showAcc) {
    ctx.strokeStyle = '#ff8fa3'; ctx.lineWidth = 1.5;
    ctx.beginPath(); ctx.moveTo(x, y);
    ctx.lineTo(x + b.ax * 0.02 * cam.zoom, y + b.ay * 0.02 * cam.zoom); ctx.stroke();
  }
}

let drag = null;   // {sx, sy, cx, cy} — экранная тянущаяся стрелка

function render() {
  drawBackground();
  if (trailsOn) for (const b of bodies) drawTrail(b);
  for (const b of bodies) drawBody(b);
  if (showVel || showAcc) for (const b of bodies) drawArrows(b, w2sX(b.x), w2sY(b.y));

  // превью размещения
  if (drag) {
    ctx.strokeStyle = '#7fd4ff';
    ctx.lineWidth = 1.5;
    ctx.setLineDash([5, 4]);
    ctx.beginPath(); ctx.moveTo(drag.sx, drag.sy); ctx.lineTo(drag.cx, drag.cy); ctx.stroke();
    ctx.setLineDash([]);
    // стрелка
    const ang = Math.atan2(drag.cy - drag.sy, drag.cx - drag.sx);
    ctx.beginPath();
    ctx.moveTo(drag.cx, drag.cy);
    ctx.lineTo(drag.cx - 9 * Math.cos(ang - 0.4), drag.cy - 9 * Math.sin(ang - 0.4));
    ctx.lineTo(drag.cx - 9 * Math.cos(ang + 0.4), drag.cy - 9 * Math.sin(ang + 0.4));
    ctx.closePath();
    ctx.fillStyle = '#7fd4ff'; ctx.fill();
    // кружок будущего тела
    ctx.beginPath(); ctx.arc(drag.sx, drag.sy, el.btype.value === 'star'
      ? starRadius(parseFloat(el.starmass.value)) * cam.zoom
      : parseFloat(el.size.value) * cam.zoom, 0, 6.2832);
    ctx.strokeStyle = '#7fd4ffaa'; ctx.stroke();
  }
}

/* ============================================================
   4. ВВОД: мышь, клавиатура, камера
   ============================================================ */

const el = {
  mode: document.getElementById('mode'), btype: document.getElementById('btype'),
  odir: document.getElementById('odir'),
  size: document.getElementById('size'), dens: document.getElementById('dens'),
  starmass: document.getElementById('starmass'),
  G: document.getElementById('G'), speed: document.getElementById('speed'),
  substeps: document.getElementById('substeps'), soft: document.getElementById('soft'),
  cbNbody: document.getElementById('cbNbody'), cbColl: document.getElementById('cbColl'),
  cbFixed: document.getElementById('cbFixed'), cbTrails: document.getElementById('cbTrails'),
  presetSel: document.getElementById('presetSel'), btnPreset: document.getElementById('btnPreset'),
  btnPause: document.getElementById('btnPause'), btnReset: document.getElementById('btnReset'),
  btnClear: document.getElementById('btnClear'), btnCam: document.getElementById('btnCam'),
  stCount: document.getElementById('stCount'), stEnergy: document.getElementById('stEnergy'),
  stFps: document.getElementById('stFps'),
  vSize: document.getElementById('vSize'), vDens: document.getElementById('vDens'),
  vStar: document.getElementById('vStar'), vG: document.getElementById('vG'),
  vSpeed: document.getElementById('vSpeed'), vSub: document.getElementById('vSub'),
  vSoft: document.getElementById('vSoft'),
};

// координаты события относительно canvas (canvas смещён на 300px влево)
function evXY(e) {
  const r = canvas.getBoundingClientRect();
  return { x: e.clientX - r.left, y: e.clientY - r.top };
}

let panning = null;   // {sx, sy, camx, camy, btn}

canvas.addEventListener('pointerdown', (e) => {
  canvas.setPointerCapture(e.pointerId);
  if (e.button === 2 || e.button === 1) {          // ПКМ / СКМ — панорама
    panning = { sx: e.clientX, sy: e.clientY, camx: cam.x, camy: cam.y };
    e.preventDefault();
    return;
  }
  if (e.button !== 0) return;
  const p = evXY(e);
  if (el.mode.value === 'drag') {
    drag = { sx: p.x, sy: p.y, cx: p.x, cy: p.y };
  } else {
    const placed = spawnOrbitPlanet(s2wX(p.x), s2wY(p.y));
    if (!placed) spawnFree(s2wX(p.x), s2wY(p.y), 0, 0);  // нет звезды — свободный объект
  }
});

canvas.addEventListener('pointermove', (e) => {
  if (panning) {
    cam.x = panning.camx - (e.clientX - panning.sx) / cam.zoom;
    cam.y = panning.camy - (e.clientY - panning.sy) / cam.zoom;
    return;
  }
  if (drag) {
    const p = evXY(e);
    drag.cx = p.x; drag.cy = p.y;
  }
});

canvas.addEventListener('pointerup', (e) => {
  if (panning) { panning = null; return; }
  if (drag) {
    // вектор скорости: направление и длина стрелки, ~2 миров. ед. скорости за пиксель
    const vx = (drag.cx - drag.sx) / cam.zoom * 2;
    const vy = (drag.cy - drag.sy) / cam.zoom * 2;
    spawnFree(s2wX(drag.sx), s2wY(drag.sy), vx, vy);
    drag = null;
  }
});
canvas.addEventListener('pointercancel', () => { panning = null; drag = null; });
canvas.addEventListener('contextmenu', (e) => e.preventDefault());

// зум колесом «к курсору»
canvas.addEventListener('wheel', (e) => {
  e.preventDefault();
  const p = evXY(e);
  const wx = s2wX(p.x), wy = s2wY(p.y);
  const k = Math.exp(-e.deltaY * 0.0012);
  cam.zoom = Math.min(12, Math.max(0.08, cam.zoom * k));
  cam.x = wx - (p.x - W / 2) / cam.zoom;
  cam.y = wy - (p.y - H / 2) / cam.zoom;
}, { passive: false });

window.addEventListener('keydown', (e) => {
  if (e.code === 'Space') {
    e.preventDefault();
    paused = !paused;
    el.btnPause.textContent = paused ? '▶ Продолжить' : '⏸ Пауза';
  }
});

/* ============================================================
   5. UI: привязка элементов и главный цикл
   ============================================================ */

// инициализация подписей ползунков
function syncLabels() {
  el.vSize.textContent = el.size.value;
  el.vDens.textContent = el.dens.value;
  el.vStar.textContent = el.starmass.value;
  el.vG.textContent = el.G.value;
  el.vSpeed.textContent = (+el.speed.value).toFixed(1);
  el.vSub.textContent = el.substeps.value;
  el.vSoft.textContent = (+el.soft.value).toFixed(1);
}

function syncGlobals() {
  G = +el.G.value;
  timeScale = +el.speed.value;
  substeps = +el.substeps.value;
  softening = +el.soft.value;
  syncLabels();
}

el.size.addEventListener('input', syncLabels);
el.dens.addEventListener('input', syncLabels);
el.starmass.addEventListener('input', syncLabels);
el.G.addEventListener('input', syncGlobals);
el.speed.addEventListener('input', syncGlobals);
el.substeps.addEventListener('input', syncGlobals);
el.soft.addEventListener('input', syncGlobals);

el.cbFixed.addEventListener('change', applyFixed);
el.cbTrails.addEventListener('change', () => { trailsOn = el.cbTrails.checked; if (!trailsOn) bodies.forEach(b => b.trail = []); });
el.cbNbody.addEventListener('change', () => { nbodyOn = el.cbNbody.checked; });
el.cbColl.addEventListener('change', () => { collisionsOn = el.cbColl.checked; });

el.btnPreset.addEventListener('click', () => loadPreset(el.presetSel.value));
el.btnReset.addEventListener('click', () => loadPreset(lastPreset));
el.btnClear.addEventListener('click', clearBodies);
el.btnCam.addEventListener('click', () => { cam.x = 0; cam.y = 0; cam.zoom = 1; });
el.btnPause.addEventListener('click', () => {
  paused = !paused;
  el.btnPause.textContent = paused ? '▶ Продолжить' : '⏸ Пауза';
});

syncGlobals();
resize();
window.addEventListener('resize', resize);

/* --- статистика --- */
let statTimer = 0, fpsEMA = 60;
function updateStats(dtReal) {
  if (dtReal > 0) fpsEMA = fpsEMA * 0.92 + (1 / dtReal) * 0.08;
  statTimer += dtReal;
  if (statTimer < 0.2) return;
  statTimer = 0;
  el.stCount.textContent = bodies.length;
  el.stFps.textContent = Math.round(fpsEMA);
  const E = totalEnergy();
  el.stEnergy.textContent = (E / 1000).toFixed(1) + ' тыс.';
}

/* --- главный цикл --- */
let lastT = performance.now();
function frame(now) {
  requestAnimationFrame(frame);
  let dtReal = (now - lastT) / 1000;
  lastT = now;
  if (dtReal > 0.05) dtReal = 0.05;          // защита от «скачка» при переключении вкладки

  if (!paused) {
    const dt = dtReal * timeScale;
    const h = dt / substeps;
    for (let i = 0; i < substeps; i++) stepPhysics(h);
    if (collisionsOn) handleCollisions();
    if (trailsOn) pushTrails();
    simTime += dt;
  }

  render();
  updateStats(dtReal);
}

loadPreset('solar');
requestAnimationFrame(frame);
