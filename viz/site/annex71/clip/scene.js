/* floor-day: one day (2019-01-14) in the floor section of house O5's living room, as the 2-D model computes it, driven
   by the measured supply temperature, flow and air temperatures (IEA EBC Annex 71, CC BY-SA 4.0). This file holds no
   data: build.sh inlines the git-ignored clip-floor-day.json (written by derive.py) into the page as dataset "floor".

   Picture (no words; numbers, units and symbols only):
   - two sections side by side in true geometry, 3 px per mm at 1920x1080: left section 0 at the manifold (pipe a =
     supply water entering, pipe b = return water leaving), right section 31 where the flow turns back. The concrete
     slab (220 mm) is drawn as its top 40 mm and bottom 30 mm with a break mark between; no layer is stretched.
   - the model's temperature field, linear inside each triangle (P1, as the model holds it), one viridis scale for both
     sections and the whole day (limits from the data, rounded outwards); pipes drawn as full circles (17 mm) centred on
     the section edges, filled with their water temperature (the model's section holds half of each pipe).
   - colour bar with degree ticks; the C1 return on the same scale, model filled, measurement hollow, both shown only
     while the measured C1 flow is on (the return is comparable only while water flows).
   - clock (interval end, hh:mm), the measured supply temperature at pipe a, the setpoint (17 / 21 C) with a pulse
     when it switches, a pump symbol filled while the measured C1 flow is on, and a day strip (setpoint step line,
     flow-on blocks) revealed up to the clock.
   Timing: 144 interval ends, 0.1 s each from 1.0 s (the first held from the start), the last held to the end (2.2 s).
   Rendered at 1920x1080, scaled to 1280x720 in the encode; nothing below y = 800 px here (bottom 25 % is y > 810). */

const N_ST = 144, T_START = 1.0, DT = 0.1, T_END = 17.5;
const stampAt = t => Math.max(0, Math.min(N_ST - 1, Math.floor((t - T_START) / DT + 1e-6)));
const stampStart = i => (i === 0 ? 0 : T_START + DT * i);
window.MX_TIMINGS = { total: T_END, lines: [
  { i: 1, text: 'day', start: 0, end: stampStart(N_ST - 1), section: 1 },
  { i: 2, text: 'hold', start: stampStart(N_ST - 1), end: T_END, section: 1 }
] };
const F = MX.setup({ style: 'hanji-light', format: '16:9', lang: 'en' });
const S = MX.S, px = MX.px;
const INK = S.name === 'hanji-dark' ? '#DCD8D4' : '#1C1C1E';
if (S.bg !== (S.name === 'hanji-dark' ? '#1E1C1A' : '#F3EDDF')) throw new Error('unexpected background ' + S.bg);

// ---------- data ----------
const D = MX.data('floor');
const [LO, HI] = D.colour_limits;
const G = D.geometry;
const NODES = D.nodes, TRIS = D.tris, NT = TRIS.length / 3;
if (D.clock.length !== N_ST || D.field_manifold.length !== N_ST) throw new Error('expected 144 stamps');
const SWITCH = [];                                       // stamps where the setpoint changes (06:10 and 23:10)
for (let i = 1; i < N_ST; i++) if (D.setpoint_living_C[i] !== D.setpoint_living_C[i - 1]) SWITCH.push(i);

// viridis, 17 stops (viridisLite::viridis(17)), linear in sRGB, 256-entry table
const VIR = ['#440154', '#48186A', '#472D7B', '#424086', '#3B528B', '#33638D', '#2C728E', '#26828E', '#21908C',
             '#1F9F88', '#27AD81', '#3EBC74', '#5DC863', '#82D34D', '#AADC32', '#D5E21A', '#FDE725']
  .map(h => [1, 3, 5].map(k => parseInt(h.slice(k, k + 2), 16)));
const LUT = new Uint8ClampedArray(256 * 3);
for (let k = 0; k < 256; k++) {
  const f = k / 255 * (VIR.length - 1), j = Math.min(VIR.length - 2, Math.floor(f)), u = f - j;
  for (let c = 0; c < 3; c++) LUT[3 * k + c] = Math.round(VIR[j][c] + (VIR[j + 1][c] - VIR[j][c]) * u);
}
const lutIndex = v => Math.max(0, Math.min(255, Math.round((v - LO) / (HI - LO) * 255)));
const lutCss = v => { const k = 3 * lutIndex(v); return `rgb(${LUT[k]},${LUT[k + 1]},${LUT[k + 2]})`; };

// ---------- geometry of the drawing (px at 1920x1080) ----------
const PPM = px(3000);                                    // px per metre (3 px per mm)
const W_SEC = G.pitch * PPM;                             // 300 px
const Z_TOP = G.layer_tops[4], Z_CUT_HI = 0.18, Z_CUT_LO = 0.03;
const H_TOP = (Z_TOP - Z_CUT_HI) * PPM, GAP = px(28), H_BOT = Z_CUT_LO * PPM, H_SEC = H_TOP + GAP + H_BOT;
const SEC_Y = px(96);
const SECS = [{ key: 'manifold', x: px(640) }, { key: 'turning', x: px(1080) }];
const zToY = z => (z >= Z_CUT_HI ? SEC_Y + (Z_TOP - z) * PPM : SEC_Y + H_TOP + GAP + (Z_CUT_LO - z) * PPM);
const R_PIPE = G.pipe_d / 2 * PPM;
const ZIG = px(6), ZIG_W = px(20);

// Pixel -> (triangle, barycentric weights), once: the same mesh serves both sections.
const PW = Math.round(W_SEC), PH = Math.round(H_SEC);
const I0 = new Int32Array(PW * PH).fill(-1), I1 = new Int32Array(PW * PH), I2 = new Int32Array(PW * PH);
const W0 = new Float32Array(PW * PH), W1 = new Float32Array(PW * PH), W2 = new Float32Array(PW * PH);
(function locate() {
  const BX = 0.002, NX = Math.ceil(G.pitch / BX) + 1, NZ = Math.ceil(Z_TOP / BX) + 1;
  const buckets = Array.from({ length: NX * NZ }, () => []);
  for (let t = 0; t < NT; t++) {
    let x0 = Infinity, x1 = -Infinity, z0 = Infinity, z1 = -Infinity;
    for (let k = 0; k < 3; k++) { const n = TRIS[3 * t + k]; x0 = Math.min(x0, NODES[2 * n]); x1 = Math.max(x1, NODES[2 * n]); z0 = Math.min(z0, NODES[2 * n + 1]); z1 = Math.max(z1, NODES[2 * n + 1]); }
    for (let bx = Math.floor(x0 / BX); bx <= Math.floor(x1 / BX); bx++)
      for (let bz = Math.floor(z0 / BX); bz <= Math.floor(z1 / BX); bz++) buckets[bz * NX + bx].push(t);
  }
  for (let py = 0; py < PH; py++) {
    const yy = py + 0.5;
    let z;
    if (yy < H_TOP) z = Z_TOP - yy / PPM;
    else if (yy >= H_TOP + GAP) z = Z_CUT_LO - (yy - H_TOP - GAP) / PPM;
    else continue;
    for (let pxi = 0; pxi < PW; pxi++) {
      const x = (pxi + 0.5) / PPM;
      const list = buckets[Math.floor(z / BX) * NX + Math.floor(x / BX)] || [];
      for (const t of list) {
        const a = TRIS[3 * t], b = TRIS[3 * t + 1], c = TRIS[3 * t + 2];
        const ax = NODES[2 * a], az = NODES[2 * a + 1], bx = NODES[2 * b], bz = NODES[2 * b + 1], cx = NODES[2 * c], cz = NODES[2 * c + 1];
        const det = (bz - cz) * (ax - cx) + (cx - bx) * (az - cz);
        const l0 = ((bz - cz) * (x - cx) + (cx - bx) * (z - cz)) / det;
        const l1 = ((cz - az) * (x - cx) + (ax - cx) * (z - cz)) / det;
        const l2 = 1 - l0 - l1, e = -1e-9;
        if (l0 >= e && l1 >= e && l2 >= e) {
          const q = py * PW + pxi;
          I0[q] = a; I1[q] = b; I2[q] = c; W0[q] = l0; W1[q] = l1; W2[q] = l2;
          break;
        }
      }
    }
  }
})();

// The field image of one section at one stamp (memoised per section and stamp; the result depends on them only).
const OFF = SECS.map(() => { const c = document.createElement('canvas'); c.width = PW; c.height = PH; return c; });
const memo = [-1, -1];
function fieldImage(si, st) {
  if (memo[si] === st) return OFF[si];
  const T = D['field_' + SECS[si].key][st];              // centi-degrees C per node
  const c2 = OFF[si].getContext('2d'), img = c2.createImageData(PW, PH), p = img.data;
  for (let q = 0; q < PW * PH; q++) {
    if (I0[q] < 0) { p[4 * q + 3] = 0; continue; }
    const v = (W0[q] * T[I0[q]] + W1[q] * T[I1[q]] + W2[q] * T[I2[q]]) / 100;
    const k = 3 * lutIndex(v);
    p[4 * q] = LUT[k]; p[4 * q + 1] = LUT[k + 1]; p[4 * q + 2] = LUT[k + 2]; p[4 * q + 3] = 255;
  }
  c2.putImageData(img, 0, 0);
  memo[si] = st;
  return OFF[si];
}

// Outline paths with the break mark: a zigzag at the bottom of the upper block and at the top of the lower block.
function zigzag(ctx, x0, x1, y, dir) {                   // from x0 to x1 along y, teeth towards dir (+1 down, -1 up)
  const n = Math.round(Math.abs(x1 - x0) / ZIG_W), s = (x1 - x0) / n;
  for (let k = 1; k <= n; k++) ctx.lineTo(x0 + s * (k - 0.5), y + dir * ZIG), ctx.lineTo(x0 + s * k, y);
}
function sectionPath(ctx, x) {                        // both blocks as one path (two closed subpaths)
  const yb = SEC_Y + H_TOP - ZIG, yt = SEC_Y + H_TOP + GAP + ZIG, ye = SEC_Y + H_SEC;
  ctx.beginPath();
  ctx.moveTo(x, SEC_Y); ctx.lineTo(x + W_SEC, SEC_Y); ctx.lineTo(x + W_SEC, yb); zigzag(ctx, x + W_SEC, x, yb, 1); ctx.closePath();
  ctx.moveTo(x, yt); zigzag(ctx, x, x + W_SEC, yt, -1); ctx.lineTo(x + W_SEC, ye); ctx.lineTo(x, ye); ctx.closePath();
}

// ---------- left column, colour bar ----------
const CLOCK = { x: px(115), y: px(96) };
const SUP = { xr: px(556), y: zToY(G.pipe_z) };
const SET = { x: px(140), y: px(410) }, PUMP = { x: px(140), y: px(505) };
const STRIP = { x0: px(130), x1: px(512), yHi: px(585), yLo: px(615), fy: px(632), fh: px(18), ty: px(660) };
const BAR = { x: px(1500), w: px(40), y0: px(150), y1: SEC_Y + H_TOP };
const barY = v => BAR.y1 - (v - LO) / (HI - LO) * (BAR.y1 - BAR.y0);

function house(ctx, x, y, a) {                           // a house outline: the room the setpoint is for
  ctx.save(); ctx.globalAlpha *= a; ctx.strokeStyle = INK; ctx.lineWidth = px(3.5); ctx.lineJoin = 'round';
  ctx.beginPath(); ctx.moveTo(x - px(18), y - px(4)); ctx.lineTo(x, y - px(22)); ctx.lineTo(x + px(18), y - px(4));
  ctx.moveTo(x - px(13), y - px(9)); ctx.lineTo(x - px(13), y + px(18)); ctx.lineTo(x + px(13), y + px(18)); ctx.lineTo(x + px(13), y - px(9));
  ctx.stroke(); ctx.restore();
}
function pump(ctx, x, y, on, a) {                        // ISO pump symbol: circle with a triangle; filled while flow is on
  const r = px(22);
  ctx.save(); ctx.globalAlpha *= a; ctx.strokeStyle = INK; ctx.fillStyle = INK; ctx.lineWidth = px(3.5); ctx.lineJoin = 'round';
  ctx.beginPath(); ctx.arc(x, y, r, 0, 2 * Math.PI); ctx.stroke();
  ctx.beginPath(); ctx.moveTo(x - r * 0.55, y - r * 0.82); ctx.lineTo(x + r, y); ctx.lineTo(x - r * 0.55, y + r * 0.82); ctx.closePath();
  if (on) ctx.fill(); ctx.stroke();
  ctx.restore();
}

MX.run(function scene(ctx, t) {
  const a = MX.win(t, 0, 0.5, 'outCubic');
  const st = stampAt(t);

  // ---- sections ----
  SECS.forEach((sec, si) => {
    const img = fieldImage(si, st);
    ctx.save(); ctx.globalAlpha *= a;
    sectionPath(ctx, sec.x);
    ctx.save(); ctx.clip(); ctx.drawImage(img, sec.x, SEC_Y); ctx.restore();
    // layer interfaces (concrete top, fill top, PUR board top, PUR panel top): a light-and-dark cased line
    for (const z of G.layer_tops.slice(0, 4)) {
      const y = zToY(z);
      ctx.lineWidth = px(3.5); ctx.strokeStyle = S.bg; ctx.globalAlpha = a * 0.85;
      ctx.beginPath(); ctx.moveTo(sec.x, y); ctx.lineTo(sec.x + W_SEC, y); ctx.stroke();
      ctx.lineWidth = px(1.3); ctx.strokeStyle = INK; ctx.globalAlpha = a;
      ctx.beginPath(); ctx.moveTo(sec.x, y); ctx.lineTo(sec.x + W_SEC, y); ctx.stroke();
    }
    ctx.globalAlpha = a; ctx.strokeStyle = INK; ctx.lineWidth = px(2.5); ctx.lineJoin = 'round';
    sectionPath(ctx, sec.x); ctx.stroke();
    // pipes: full circles centred on the section edges, filled with their water temperature
    const py = zToY(G.pipe_z), water = D.pipes[sec.key][st];
    [0, W_SEC].forEach((dx, k) => {
      ctx.beginPath(); ctx.arc(sec.x + dx, py, R_PIPE, 0, 2 * Math.PI);
      ctx.fillStyle = lutCss(water[k]); ctx.fill(); ctx.lineWidth = px(2.5); ctx.stroke();
    });
    ctx.restore();
  });

  // ---- clock ----
  MX.text(ctx, D.clock[st], CLOCK.x, CLOCK.y, { size: 84, weight: 700, mono: true, color: INK, alpha: a, group: 'clock' });

  // ---- measured supply at pipe a of the manifold section ----
  const sup = D.supply_measured_C[st];
  MX.text(ctx, sup.toFixed(1) + ' °C', SUP.xr, SUP.y - px(40) * 0.65, { size: 40, weight: 600, mono: true, color: INK, align: 'right', alpha: a, group: 'supply' });
  MX.arrow(ctx, SUP.xr + px(10), SUP.y, SECS[0].x - R_PIPE - px(6), SUP.y, 1, { color: INK, width: 3.5, head: 16, alpha: a });

  // ---- setpoint, with a pulse when it switches ----
  house(ctx, SET.x, SET.y, a);
  MX.text(ctx, D.setpoint_living_C[st].toFixed(0) + ' °C', SET.x + px(70), SET.y - px(52) * 0.65, { size: 52, weight: 700, mono: true, color: INK, alpha: a, group: 'setpoint' });
  for (const sw of SWITCH) {
    const t0 = stampStart(sw);
    if (t >= t0 && t < t0 + 0.6) {
      const u = (t - t0) / 0.6;
      ctx.save(); ctx.globalAlpha *= a * (1 - u); ctx.strokeStyle = INK; ctx.lineWidth = px(3);
      ctx.beginPath(); ctx.arc(SET.x, SET.y - px(2), px(30) + px(18) * MX.ease.outCubic(u), 0, 2 * Math.PI); ctx.stroke(); ctx.restore();
    }
  }

  // ---- pump: filled while the measured C1 flow is on ----
  pump(ctx, PUMP.x, PUMP.y, D.C1_flow_lph[st] > 0, a);

  // ---- day strip: setpoint step line and flow-on blocks up to the clock; hour ticks ----
  const hx = m => STRIP.x0 + (STRIP.x1 - STRIP.x0) * m / 1440;
  ctx.save(); ctx.globalAlpha *= a;
  ctx.strokeStyle = S.name === 'hanji-dark' ? '#3E3A38' : '#D6D2C6'; ctx.lineWidth = px(2);
  ctx.beginPath(); ctx.moveTo(STRIP.x0, STRIP.fy + STRIP.fh + px(4)); ctx.lineTo(STRIP.x1, STRIP.fy + STRIP.fh + px(4)); ctx.stroke();
  ctx.strokeStyle = INK; ctx.fillStyle = INK; ctx.lineWidth = px(3); ctx.lineJoin = 'miter';
  ctx.beginPath();
  for (let i = 0; i <= st; i++) {
    const y = D.setpoint_living_C[i] > 19 ? STRIP.yHi : STRIP.yLo, m0 = i * 10, m1 = (i + 1) * 10;
    if (i === 0) ctx.moveTo(hx(m0), y); else ctx.lineTo(hx(m0), y);
    ctx.lineTo(hx(m1), y);
  }
  ctx.stroke();
  for (let i = 0; i <= st; i++) {                       // flow-on blocks, one rectangle per run of on-intervals
    if (!(D.C1_flow_lph[i] > 0)) continue;
    let j = i; while (j + 1 <= st && D.C1_flow_lph[j + 1] > 0) j++;
    ctx.fillRect(hx(i * 10), STRIP.fy, hx((j + 1) * 10) - hx(i * 10), STRIP.fh);
    i = j;
  }
  for (const h of [0, 6, 12, 18, 24]) {
    ctx.beginPath(); ctx.moveTo(hx(h * 60), STRIP.fy + STRIP.fh + px(4)); ctx.lineTo(hx(h * 60), STRIP.fy + STRIP.fh + px(12)); ctx.stroke();
  }
  ctx.restore();
  for (const h of [0, 6, 12, 18, 24])
    MX.text(ctx, String(h), hx(h * 60), STRIP.ty, { size: 26, weight: 500, mono: true, color: INK, align: 'center', alpha: a, group: 'strip' });

  // ---- colour bar with degree ticks, and the C1 return: model filled, measurement hollow ----
  ctx.save(); ctx.globalAlpha *= a;
  for (let y = Math.floor(BAR.y0); y < BAR.y1; y++) {
    const v = LO + (BAR.y1 - (y + 0.5)) / (BAR.y1 - BAR.y0) * (HI - LO);
    ctx.fillStyle = lutCss(v); ctx.fillRect(BAR.x, y, BAR.w, 1.02);
  }
  ctx.strokeStyle = INK; ctx.lineWidth = px(2.5); ctx.strokeRect(BAR.x, BAR.y0, BAR.w, BAR.y1 - BAR.y0);
  ctx.lineWidth = px(2.5);
  for (let v = Math.ceil(LO / 2) * 2; v <= HI; v += 2) {
    ctx.beginPath(); ctx.moveTo(BAR.x + BAR.w, barY(v)); ctx.lineTo(BAR.x + BAR.w + px(10), barY(v)); ctx.stroke();
  }
  const rm = D.C1_return_model_C[st], rx = D.C1_return_measured_C[st];
  const MX_X = BAR.x - px(26), MS_X = BAR.x - px(60), RR = px(10);
  // Both return markers only while the measured C1 flow is on: a return temperature is comparable only while water flows.
  if (D.C1_flow_lph[st] > 0) {
  ctx.lineWidth = px(2.5);
  ctx.beginPath(); ctx.moveTo(MS_X + RR, barY(rx)); ctx.lineTo(BAR.x, barY(rx)); ctx.moveTo(MX_X + RR, barY(rm)); ctx.lineTo(BAR.x, barY(rm)); ctx.stroke();
  ctx.fillStyle = S.bg; ctx.lineWidth = px(3.5);
  ctx.beginPath(); ctx.arc(MS_X, barY(rx), RR, 0, 2 * Math.PI); ctx.fill(); ctx.stroke();      // measured: hollow
  ctx.fillStyle = INK;
  ctx.beginPath(); ctx.arc(MX_X, barY(rm), RR + px(1), 0, 2 * Math.PI); ctx.fill();               // model: filled
  }
  ctx.restore();
  for (let v = Math.ceil(LO / 2) * 2; v <= HI; v += 2)
    MX.text(ctx, String(v), BAR.x + BAR.w + px(16), barY(v) - px(28) * 0.65, { size: 28, weight: 500, mono: true, color: INK, alpha: a, group: 'bar' });
  MX.text(ctx, '°C', BAR.x + BAR.w / 2, BAR.y0 - px(56), { size: 30, weight: 600, mono: true, color: INK, align: 'center', alpha: a, group: 'bar' });
});
