'use strict';
// Working figures for "The Discriminant Resolvent of the A_5-Cubic Pencil".
// loops:  the three rational and two golden sheets along closed paths of the parameter (after Theorem 1.2).
// sheets: the deck group of the splitting cover on rational points (after Corollary 4.2).
// Both use only the equations of the covers in Section 4: r^2 = T, r = 9t and
// (r-3a)/(r+3a) = ((v-a)/(v+a))^3 with a^2 = -3.
function createPlateControls($, element) {
  const SVG = 'http://www.w3.org/2000/svg', READ = 'paper/cubic-gluing-resolvent/read/';
  const NAMES = ['A', 'B', 'C'];
  let current = null;

  function drawn(name, attributes, text) {
    const el = document.createElementNS(SVG, name);
    for (const [key, value] of Object.entries(attributes)) el.setAttribute(key, value);
    if (text !== undefined) el.textContent = text;
    return el;
  }
  // A row of buttons of which one is pressed. The buttons stay, and only their state changes.
  function choice(row, items, get, set) {
    row.append(...items.map(([value, label]) => {
      const b = element('button', label);
      b.type = 'button';
      b.dataset.value = String(value);
      b.onclick = () => { set(value); current.draw(); };
      return b;
    }));
    return () => { for (const b of row.querySelectorAll('button')) b.setAttribute('aria-pressed', String(b.dataset.value === String(get()))); };
  }
  function rows(body, data) {
    body.replaceChildren(...data.map(({ cells, now }) => {
      const row = element('tr', '');
      if (now) row.className = 'now';
      row.append(...cells.map(value => element('td', String(value))));
      return row;
    }));
  }

  // Complex numbers as [real, imaginary].
  const add = ([a, b], [c, d]) => [a + c, b + d], sub = ([a, b], [c, d]) => [a - c, b - d];
  const mul = ([a, b], [c, d]) => [a * c - b * d, a * d + b * c];
  const div = ([a, b], [c, d]) => { const n = c * c + d * d; return [(a * c + b * d) / n, (b * c - a * d) / n]; };
  const size = ([a, b]) => Math.hypot(a, b), polar = (r, angle) => [r * Math.cos(angle), r * Math.sin(angle)];
  const ROOT = [0, Math.sqrt(3)];                                 // a, a square root of -3
  const kummer = z => div(sub(z, ROOT), add(z, ROOT));            // (v-a)/(v+a)

  // ---- loops

  // The start t = 10/27 has T = 100/9 and r = 10/3. Its three sheets are v = -2, 1/3, 5.
  const START = 10 / 27, SHEETS = [[-2, 0], [1 / 3, 0], [5, 0]], STEPS = 600;
  const circle = (x, y, turn) => {
    const from = Math.atan2(-y, START - x), radius = Math.hypot(START - x, y);
    return s => add([x, y], polar(radius, from + 2 * Math.PI * turn * s));
  };
  const FAR = polar(1.5, Math.PI / 4);
  const PATHS = {
    half: ['Half turn, t to −t', s => polar(START, Math.PI * s)],
    zero: ['Around 0', s => polar(START, 2 * Math.PI * s)],
    upper: ['Around i/√3', circle(.4, .65, 1)],
    lower: ['Around −i/√3', circle(.4, -.65, 1)],
    chordal: ['Around 3/√5', circle(1, 0, 1)],
    infinity: ['Around ∞', s => {
      const out = p => add([START * (1 - p), 0], [FAR[0] * p, FAR[1] * p]);
      return s < .2 ? out(s / .2) : s > .8 ? out((1 - s) / .2) : mul(FAR, polar(1, 2 * Math.PI * (s - .2) / .6));
    }],
  };
  // Where the labels of the singular values stand beside their crosses, so that no path runs through them.
  const ABOVE = [0, -14], BELOW = [0, 17], INTO = [8, 0, 'from'], BACK = [-8, 0, 'to'];
  const LABELS = {
    '0': { upper: [9, 5], lower: [9, -5], other: [9, 0] },
    'i/√3': { upper: INTO, lower: BACK, other: ABOVE },
    '−i/√3': { upper: BACK, lower: INTO, other: BELOW },
    '3/√5': { lower: ABOVE, chordal: [-22, 15], infinity: [-22, 15], other: BELOW },
    '−3/√5': { upper: ABOVE, chordal: [22, -14], infinity: [22, -14], other: BELOW },
  };
  const tracks = new Map();
  // Follow each sheet by continuity. Its place w satisfies w^3 = (r-3a)/(r+3a), so the three sheets are at angles of 120 degrees.
  function track(key) {
    if (!tracks.has(key)) {
      const third = polar(1, 2 * Math.PI / 3), t = [], places = [SHEETS.map(kummer)];
      for (let k = 0; k <= STEPS; k++) {
        t.push(PATHS[key][1](k / STEPS));
        if (!k) continue;
        const r = mul([9, 0], t[k]), three = mul([3, 0], ROOT), cube = div(sub(r, three), add(r, three));
        const first = polar(Math.cbrt(size(cube)), Math.atan2(cube[1], cube[0]) / 3);
        const options = [first, mul(first, third), mul(mul(first, third), third)];
        places.push(places[k - 1].map(w => options.reduce((best, z) => size(sub(z, w)) < size(sub(best, w)) ? z : best)));
      }
      const closed = size(sub(t[STEPS], t[0])) < 1e-9;
      // A rational sheet is y = -(v^2+3)/4. When r changes sign, the same sheet has -v in place of v, and 1/w in place of w.
      const home = SHEETS.map(kummer).map(w => closed ? w : div([1, 0], w));
      const ends = places[STEPS].map(w => home.findIndex(z => size(sub(z, w)) < 1e-6));
      tracks.set(key, { t, places, home, ends, closed });
    }
    return tracks.get(key);
  }
  function movement(ends) {
    const moved = ends.map((to, from) => [from, to]).filter(([from, to]) => from !== to);
    if (!moved.length) return 'all stay';
    if (moved.length === 2) return NAMES[moved[0][0]] + ' and ' + NAMES[moved[0][1]] + ' change places';
    return 'A → ' + NAMES[ends[0]] + ' → ' + NAMES[ends[ends[0]]] + ' → A';
  }
  const arrows = ends => movement(ends).replace(' and ', ' ↔ ').replace(' change places', '');
  const near = (x, digits) => { const s = Math.abs(x).toFixed(digits); return (x < 0 && Number(s) ? '−' : '') + s; };
  const complex = ([a, b], digits = 2) => {
    const real = near(a, digits), imaginary = near(Math.abs(b), digits);
    return Number(imaginary) ? real + (b < 0 ? ' − ' : ' + ') + imaginary + 'i' : real;
  };

  function loops(box) {
    box.innerHTML =
      '<p>Move the signed parameter t along a path and follow the five sheets. When do the two golden sheets change places?</p>' +
      '<div class="figure-controls" id="path" role="group" aria-label="Path of the parameter"></div>' +
      '<svg class="lp-svg" viewBox="0 0 460 262" role="img"></svg>' +
      '<div class="figure-controls"><label for="along">Position on the path</label>' +
      '<input id="along" type="range" min="0" max="100" step="1"><span id="alongValue"></span></div>' +
      '<p id="result" class="figure-result" role="status"></p>' +
      '<table><thead><tr><th>Path</th><th>Rational sheets</th><th>Golden sheets</th></tr></thead><tbody id="outcomes"></tbody></table>' +
      '<p id="rule"></p>' +
      '<p><a data-passage href="' + READ + '#lem:sign">Read the lemma on the two signs →</a></p>';
    let path = 'half', along = 0;
    const el = id => box.querySelector('#' + id);
    const pressed = choice(el('path'), Object.entries(PATHS).map(([key, [name]]) => [key, name]), () => path, v => { path = v; });
    el('along').oninput = () => { along = Number(el('along').value); draw(); };

    function draw() {
      pressed();
      const { t, places, home, ends, closed } = track(path), k = Math.round(along / 100 * STEPS), done = along === 100;
      const left = ([x, y]) => [112 + 66 * x, 126 - 66 * y], minus = ([x, y]) => [-x, -y];
      const line = f => 'M' + t.map(z => left(f(z)).map(c => c.toFixed(1)).join(' ')).join('L');
      // The distance from the centre is compressed, so that the whole plane fits in the disc. The angle is kept.
      const right = w => { const d = 96 * 2 / Math.PI * Math.atan(size(w)), n = size(w) || 1; return [345 + d * w[0] / n, 126 - d * w[1] / n]; };
      const svg = box.querySelector('.lp-svg');
      svg.replaceChildren(
        drawn('text', { x: 112, y: 12, class: 'cap' }, 'golden sheets, at t and −t'),
        drawn('text', { x: 345, y: 12, class: 'cap' }, 'rational sheets'),
        drawn('text', { x: 345, y: 248, class: 'cap' }, 'rings: places at the end'),
        drawn('path', { d: line(minus), class: 'path other' }), drawn('path', { d: line(z => z), class: 'path' }),
        drawn('circle', { cx: 345, cy: 126, r: 96, class: 'rim' }));
      const y = 1 / Math.sqrt(3), x = 3 / Math.sqrt(5);
      for (const [z, name] of [[[0, 0], '0'], [[0, y], 'i/√3'], [[0, -y], '−i/√3'], [[x, 0], '3/√5'], [[-x, 0], '−3/√5']]) {
        const [cx, cy] = left(z), [dx, dy, side = ''] = LABELS[name][path] || LABELS[name].other;
        svg.append(drawn('path', { d: `M${cx - 4} ${cy - 4}l8 8m0 -8l-8 8`, class: 'gap' }), drawn('text', { x: cx + dx, y: cy + dy, class: 'cap ' + side }, name));
      }
      home.forEach((w, i) => {
        const [cx, cy] = right(w), out = [345 + (cx - 345) * 1.52, 126 + (cy - 126) * 1.52];
        svg.append(drawn('circle', { cx, cy, r: 13, class: 'home' }), drawn('text', { x: out[0], y: out[1], class: 'cap' }, NAMES[i]));
      });
      places[k].forEach((w, i) => {
        const [cx, cy] = right(w);
        svg.append(drawn('circle', { cx, cy, r: 9, class: 'sheet' }), drawn('text', { x: cx, y: cy, class: 'on' }, NAMES[i]));
      });
      for (const [z, name] of [[minus(t[k]), '2'], [t[k], '1']]) {
        const [cx, cy] = left(z);
        svg.append(drawn('circle', { cx, cy, r: 8, class: 'golden' }), drawn('text', { x: cx, y: cy, class: 'on' }, name));
      }
      const T = mul([81, 0], mul(t[k], t[k])), odd = ends.filter((to, i) => to !== i).length === 2;
      const where = 't ≈ ' + complex(t[k]) + ' and T = 81t² ≈ ' + complex(T, 1);
      svg.setAttribute('aria-label', 'Left: the plane of t with the golden sheets 1 at t and 2 at −t. Right: the rational sheets A, B and C as the corners of an equilateral triangle. Now ' + where + '.');
      el('along').value = along;
      el('alongValue').textContent = along + '%';
      el('along').setAttribute('aria-valuetext', along + ' percent, ' + where);
      const outcome = 'Rational sheets: ' + movement(ends) + '. Golden sheets: ' + (closed ? 'both stay' : '1 and 2 change places') + '.';
      el('result').classList.toggle('figure-warm', done && !closed);
      el('result').classList.toggle('figure-cool', done && closed);
      el('result').textContent = done
        ? 'T is back at its first value, 100/9, and t is ' + (closed ? 'back at 10/27' : 'now −10/27') + '. ' + outcome
        : (along ? 'On the way: ' : 'At the start: ') + where + '. ' + (closed ? 'The rings mark the first places of A, B and C.' : 'The rings mark the places of A, B and C at the end, over −t. They differ from the first places because t changes sign.') + ' Move to 100% to see which ring each sheet reaches.';
      rows(el('outcomes'), Object.entries(PATHS).map(([key, [name]]) => {
        const found = track(key);
        return { cells: [name, arrows(found.ends), found.closed ? 'both stay' : '1 ↔ 2'], now: key === path };
      }));
      el('rule').textContent = odd
        ? 'One exchange among the rational sheets is an odd permutation, and the golden sheets change places too. This path closes for T but not for t, so it is no loop of the signed parameter.'
        : 'The rational sheets move by an even permutation' + (movement(ends) === 'all stay' ? ' (here none moves)' : '') + ', and the golden sheets stay. Every closed path of t in this list does the same: choosing a golden sheet leaves only the cyclic motions.';
    }
    return { draw, save: () => ({ path, along }), restore: state => { ({ path, along } = state); draw(); } };
  }

  // ---- sheets

  // Exact fractions [numerator, denominator] with a positive denominator.
  const reduced = (n, d) => {
    let a = n < 0n ? -n : n, b = d < 0n ? -d : d;
    while (b) [a, b] = [b, a % b];
    return d < 0n ? [-n / a, -d / a] : [n / a, d / a];
  };
  const q = (n, d = 1) => reduced(BigInt(n), BigInt(d));
  const plus = ([a, b], [c, d]) => reduced(a * d + c * b, b * d), times = ([a, b], [c, d]) => reduced(a * c, b * d);
  const negative = ([a, b]) => [-a, b], over = ([a, b], [c, d]) => reduced(a * d, b * c), equal = (x, y) => x[0] === y[0] && x[1] === y[1];
  const written = ([n, d]) => (n < 0n ? '−' + -n : String(n)) + (d === 1n ? '' : '/' + d);
  const square = x => times(x, x), number = ([n, d]) => Number(n) / Number(d);
  const sigma = v => over(plus(v, q(-3)), plus(v, q(1)));
  function values(v) {
    const vv = square(v), r = over(times(v, plus(q(9), negative(vv))), plus(q(1), negative(vv)));
    const y = over(negative(plus(vv, q(3))), q(4)), T = square(r), m = plus(T, q(27)), mm = square(m);
    const x = over(times(q(-4), square(square(y))), square(plus(y, q(1))));
    const terms = [times(q(4), times(x, square(x))), times(mm, square(x)), times(q(2), times(times(mm, m), x)), square(mm)];
    return { v, r, y, x, T, cubic: terms.reduce(plus) };
  }

  function sheets(box) {
    box.innerHTML =
      '<p>Choose a point v of the splitting cover and apply σ(v) = (v − 3)/(v + 1). What moves, and what stays?</p>' +
      '<div class="figure-controls" id="first" role="group" aria-label="Starting value of v"></div>' +
      '<div class="figure-controls" id="moves" role="group" aria-label="Moves"></div>' +
      '<svg class="sh-svg" viewBox="0 0 460 236" role="img"></svg>' +
      '<p id="result" class="figure-result" role="status"></p>' +
      '<table><thead><tr><th>Sheet</th><th>v</th><th>y</th><th>x</th><th>σ leads to</th></tr></thead><tbody id="triple"></tbody></table>' +
      '<p id="check"></p>' +
      '<p><a data-passage href="' + READ + '#proof-cor:kummer">Read the proof of the corollary →</a></p>';
    const FIRST = { '2': q(2), '1/2': q(1, 2), '4': q(4) };   // shown in the order of STARTS
    const STARTS = ['2', '1/2', '4'];
    let first = '2', sheet = 0, sign = 1, last = '';
    const el = id => box.querySelector('#' + id);
    // The sheets keep their names when the sign of r changes: A, B, C are the three values of y.
    const orbit = () => { const v = FIRST[first]; return [v, sigma(v), sigma(sigma(v))].map(x => sign > 0 ? x : negative(x)); };
    const next = (points, i) => points.findIndex(v => equal(v, sigma(points[i])));
    const pressed = choice(el('first'), STARTS.map(key => [key, 'Start at v = ' + key]), () => sign > 0 ? first : null, v => { first = v; sheet = 0; sign = 1; last = ''; });
    for (const [key, label, act] of [
      ['turn', 'Apply σ', () => { sheet = next(orbit(), sheet); last = 'turn'; }],
      ['reverse', 'Change the golden sheet: v to −v', () => { sign = -sign; last = 'reverse'; }]]) {
      const b = element('button', label);
      b.type = 'button';
      b.dataset.value = key;
      b.onclick = () => { act(); draw(); };
      el('moves').append(b);
    }

    function draw() {
      pressed();
      const points = orbit(), all = points.map(values), now = all[sheet], order = [0, next(points, 0), next(points, next(points, 0))];
      const at = (v, radius = 72) => { const [x, y] = kummer([number(v), 0]); return [230 + radius * x, 118 - radius * y]; };
      const svg = box.querySelector('.sh-svg');
      svg.replaceChildren(drawn('circle', { cx: 230, cy: 118, r: 72, class: 'rim' }));
      points.forEach((v, i) => {
        // An arc outside the circle from each sheet to the next, with a head at its end.
        const angle = p => { const [x, y] = kummer([number(p), 0]); return Math.atan2(y, x); };
        const from = angle(v), to = angle(sigma(v)), turn = Math.sin(to - from) > 0 ? 1 : -1, spot = a => [230 + 72 * Math.cos(a), 118 - 72 * Math.sin(a)];
        const [x1, y1] = spot(from + turn * .28), tip = from + turn * (2 * Math.PI / 3 - .28), [x2, y2] = spot(tip);
        const back = [x2 + turn * 11 * Math.sin(tip), y2 + turn * 11 * Math.cos(tip)], side = [Math.cos(tip) * 5, -Math.sin(tip) * 5];
        const cls = i === sheet ? 'arc chosen' : 'arc';
        svg.append(drawn('path', { d: `M${x1} ${y1}A72 72 0 0 ${turn > 0 ? 0 : 1} ${x2} ${y2}`, class: cls }),
          drawn('path', { d: `M${back[0] + side[0]} ${back[1] + side[1]}L${x2} ${y2}L${back[0] - side[0]} ${back[1] - side[1]}`, class: cls }));
      });
      points.forEach((v, i) => {
        const [cx, cy] = at(v), [x, y] = at(v, 98), side = Math.abs(x - 230) < 40 ? '' : x > 230 ? 'from' : 'to';
        svg.append(drawn('circle', { cx, cy, r: 13, class: i === sheet ? 'sheet chosen' : 'sheet' }), drawn('text', { x: cx, y: cy, class: 'on' }, NAMES[i]),
          drawn('text', { x, y, class: side }, 'v = ' + written(v)));
      });
      const cycle = order.map(i => NAMES[i]).join(' → ') + ' → A';
      svg.setAttribute('aria-label', 'Three points on a circle, one third of a turn apart: ' + points.map((v, i) => NAMES[i] + ' at v = ' + written(v)).join(', ') + '. Arrows show σ: ' + cycle + '.');
      const stay = 'r = ' + written(now.r) + ' and T = ' + written(now.T);
      el('result').classList.toggle('figure-cool', last !== 'reverse');
      el('result').classList.toggle('figure-warm', last === 'reverse');
      el('result').textContent = last === 'reverse'
        ? 'Now v = ' + written(now.v) + '. r changes sign and is ' + written(now.r) + '. T = ' + written(now.T) + ', y and x stay. σ now runs the other way: ' + cycle + '.'
        : last === 'turn'
          ? 'σ has led to sheet ' + NAMES[sheet] + ' with v = ' + written(now.v) + '. ' + stay + ' stay. y is now another solution for this T, and x another root of the two-division cubic.'
          : 'Sheet ' + NAMES[sheet] + ' with v = ' + written(now.v) + ' lies over ' + stay + '. Apply σ three times to return.';
      rows(el('triple'), all.map((row, i) => ({ cells: [NAMES[i], written(row.v), written(row.y), written(row.x), NAMES[next(points, i)]], now: i === sheet })));
      const zero = all.every(row => row.cubic[0] === 0n), same = all.every(row => equal(row.r, now.r));
      el('check').textContent = zero && same
        ? 'All three points give t = r/9 = ' + written(over(now.r, q(9))) + '. Each x is a root of the two-division cubic for T = ' + written(now.T) + ', with remainder exactly 0.'
        : 'The values do not satisfy the equations of the paper.';
    }
    return { draw, save: () => ({ first, sheet, sign, last }), restore: state => { ({ first, sheet, sign, last } = state); draw(); } };
  }

  const scenes = { loops, sheets };
  const captions = {
    loops: 'Crosses are the finite values of t where the cubic is singular. It is also singular at t = ∞. Left, 1 and 2 are the two square roots r = 9t and r = −9t of T. Right, the three rational sheets are drawn in the coordinate (v − a)/(v + a) with a² = −3, where they always form an equilateral triangle. Distances from the centre are compressed. The motion is computed numerically from the equations of the covers. Six paths illustrate the theorem and do not prove it.',
    sheets: 'The circle shows v in the coordinate (v − a)/(v + a), where a² = −3 and σ is a turn by one third. All values are exact fractions. They illustrate the equations of the cover at single points. That the cover belongs to the actual norm axis is a separate step of the proof.',
  };
  return {
    show(scene) {
      current = null;
      if (!scenes[scene]) return;
      const box = element('div', '', 'figure-body cgr');
      $('model').replaceChildren(box);
      $('caption').textContent = captions[scene];
      current = scenes[scene](box);
      current.scene = scene;
      current.draw();
    },
    save: () => current ? { scene: current.scene, state: current.save() } : null,
    restore(scene, saved) { if (current && saved?.scene === scene) current.restore(saved.state); },
  };
}
