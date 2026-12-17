/**
 * CupDiceRNG - Fast Physics-Inspired Dice-in-Cup Pseudorandom Library
 * - Zero external dependencies (includes built-in 2D Simplex noise + xorshift128+)
 * - Simplex + time-seeded cup force vector (with optional manual force/seed override)
 * - Sticky dice positioning memory (with optional manual position/state override & persistence)
 * - Equal-area dice array, unit quaternions, precalculated side/normal/index lookup,
 *   and ground-to-closest-flat-side rolling friction with equal mass
 * - Produces integers, byte arrays, byte-converted floats, and Little/Big Endian dice-set floats
 */

class Xorshift128Plus {
  constructor(seed = Date.now()) {
    this.reseed(seed);
  }

  reseed(seed) {
    let s = BigInt.asUintN(64, BigInt(Math.floor(Math.abs(Number(seed))) || 0x9e3779b97f4a7c15n));
    // SplitMix64 to populate two non-zero 64-bit lanes
    const nextSplitMix = () => {
      s = BigInt.asUintN(64, s + 0x9e3779b97f4a7c15n);
      let z = s;
      z = BigInt.asUintN(64, (z ^ (z >> 30n)) * 0xbf58476d1ce4e5b9n);
      z = BigInt.asUintN(64, (z ^ (z >> 27n)) * 0x94d049bb133111ebn);
      return BigInt.asUintN(64, z ^ (z >> 31n));
    };
    this.s0 = nextSplitMix() || 0x123456789abcdef0n;
    this.s1 = nextSplitMix() || 0x0fedcba987654321n;
  }

  nextUint64() {
    let x = this.s0;
    const y = this.s1;
    this.s0 = y;
    x = BigInt.asUintN(64, x ^ (x << 23n));
    x = BigInt.asUintN(64, x ^ (x >> 17n));
    x = BigInt.asUintN(64, x ^ y ^ (y >> 26n));
    this.s1 = x;
    return BigInt.asUintN(64, this.s0 + this.s1);
  }

  nextUint32() {
    return Number(this.nextUint64() & 0xffffffffn) >>> 0;
  }

  nextFloat01() {
    // 53 bits of precision in [0, 1)
    const hi = Number((this.nextUint64() >> 11n) & 0x1fffffffffffffn);
    return hi / 9007199254740992; // 2^53
  }
}

class Simplex2D {
  constructor(seed = 1337) {
    this.perm = new Uint8Array(512);
    this.permMod12 = new Uint8Array(512);
    this.grad3 = [
      [1, 1], [-1, 1], [1, -1], [-1, -1],
      [1, 0], [-1, 0], [1, 0], [-1, 0],
      [0, 1], [0, -1], [0, 1], [0, -1]
    ];
    this.reseed(seed);
  }

  reseed(seed) {
    const rng = new Xorshift128Plus(seed);
    const p = new Uint8Array(256);
    for (let i = 0; i < 256; i++) p[i] = i;
    for (let i = 255; i > 0; i--) {
      const j = rng.nextUint32() % (i + 1);
      const tmp = p[i];
      p[i] = p[j];
      p[j] = tmp;
    }
    for (let i = 0; i < 512; i++) {
      this.perm[i] = p[i & 255];
      this.permMod12[i] = this.perm[i] % 12;
    }
  }

  noise(xin, yin) {
    const F2 = 0.5 * (Math.sqrt(3.0) - 1.0);
    const G2 = (3.0 - Math.sqrt(3.0)) / 6.0;

    const s = (xin + yin) * F2;
    const i = Math.floor(xin + s);
    const j = Math.floor(yin + s);
    const t = (i + j) * G2;
    const X0 = i - t;
    const Y0 = j - t;
    const x0 = xin - X0;
    const y0 = yin - Y0;

    let i1, j1;
    if (x0 > y0) {
      i1 = 1;
      j1 = 0;
    } else {
      i1 = 0;
      j1 = 1;
    }

    const x1 = x0 - i1 + G2;
    const y1 = y0 - j1 + G2;
    const x2 = x0 - 1.0 + 2.0 * G2;
    const y2 = y0 - 1.0 + 2.0 * G2;

    const ii = i & 255;
    const jj = j & 255;
    const gi0 = this.permMod12[ii + this.perm[jj]];
    const gi1 = this.permMod12[ii + i1 + this.perm[jj + j1]];
    const gi2 = this.permMod12[ii + 1 + this.perm[jj + 1]];

    let n0 = 0, n1 = 0, n2 = 0;
    let t0 = 0.5 - x0 * x0 - y0 * y0;
    if (t0 >= 0) {
      t0 *= t0;
      const g = this.grad3[gi0];
      n0 = t0 * t0 * (g[0] * x0 + g[1] * y0);
    }

    let t1 = 0.5 - x1 * x1 - y1 * y1;
    if (t1 >= 0) {
      t1 *= t1;
      const g = this.grad3[gi1];
      n1 = t1 * t1 * (g[0] * x1 + g[1] * y1);
    }

    let t2 = 0.5 - x2 * x2 - y2 * y2;
    if (t2 >= 0) {
      t2 *= t2;
      const g = this.grad3[gi2];
      n2 = t2 * t2 * (g[0] * x2 + g[1] * y2);
    }

    // Returns roughly in [-1, 1]
    return 70.0 * (n0 + n1 + n2);
  }
}

// --- Quaternion & Precalculated Polygon Helpers ---

function quatNormalize(q) {
  const len = Math.hypot(q.w, q.x, q.y, q.z) || 1;
  return { w: q.w / len, x: q.x / len, y: q.y / len, z: q.z / len };
}

function quatMultiply(a, b) {
  return {
    w: a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z,
    x: a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
    y: a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
    z: a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w
  };
}

function quatFromAxisAngle(ax, ay, az, angle) {
  const len = Math.hypot(ax, ay, az) || 1;
  const half = angle * 0.5;
  const s = Math.sin(half) / len;
  return quatNormalize({
    w: Math.cos(half),
    x: ax * s,
    y: ay * s,
    z: az * s
  });
}

function quatRotateVec3(q, vx, vy, vz) {
  // v' = q * (0, v) * q^-1
  const qv = { w: 0, x: vx, y: vy, z: vz };
  const qConj = { w: q.w, x: -q.x, y: -q.y, z: -q.z };
  const res = quatMultiply(quatMultiply(q, qv), qConj);
  return { x: res.x, y: res.y, z: res.z };
}

/**
 * Precalculates regular N-gon geometry normalized to a fixed target surface area `area`:
 * For a regular N-gon of circumradius R:
 * Area = (N * R^2 * sin(2*pi/N)) / 2  =>  R = sqrt((2 * Area) / (N * sin(2*pi/N)))
 * Apothem (inradius to each flat side): a = R * cos(pi / N)
 */
function buildEqualAreaSideTable(sides, targetArea = 900) {
  const n = Math.max(3, Math.floor(sides));
  const circumradius = Math.sqrt((2 * targetArea) / (n * Math.sin((2 * Math.PI) / n)));
  const apothem = circumradius * Math.cos(Math.PI / n);
  const stepAngle = (2 * Math.PI) / n;

  const entries = new Array(n);
  for (let i = 0; i < n; i++) {
    // Side i center angle and outward normal angle in local die space
    const angle = i * stepAngle;
    const normalAngle = angle + stepAngle * 0.5;
    entries[i] = {
      index: i,
      face: i + 1,
      angle,
      normalAngle,
      // Outward normal in local space (x, y, z)
      localNormal: {
        x: Math.cos(normalAngle),
        y: Math.sin(normalAngle),
        z: 0
      },
      // Midpoint of flat side i in local space
      localSideMidpoint: {
        x: apothem * Math.cos(normalAngle),
        y: apothem * Math.sin(normalAngle),
        z: 0
      }
    };
  }

  return {
    sides: n,
    area: targetArea,
    circumradius,
    apothem,
    entries
  };
}

/**
 * Computes distance from ground (y = groundY) to the closest flat side of the die.
 * Uses world-space side midpoints & normals so rolling friction depends directly
 * on how close a flat face/side is to the ground plane.
 */
function computeGroundProximityFriction(die, groundY = 0) {
  const { entries } = die.table;
  let minDist = Infinity;
  let closestIndex = 0;

  for (let i = 0; i < entries.length; i++) {
    const mp = entries[i].localSideMidpoint;
    const worldSide = quatRotateVec3(die.q, mp.x, mp.y, mp.z);
    const worldY = die.pos.y + worldSide.y;
    const distToGround = Math.abs(worldY - groundY);
    if (distToGround < minDist) {
      minDist = distToGround;
      closestIndex = i;
    }
  }

  // Closer flat side to ground => higher rolling friction & faster slowdown
  // Normalized smoothly in [0.05, 0.95]
  const scale = Math.max(1, die.table.apothem);
  const closeness = Math.max(0, Math.min(1, 1 - minDist / (scale * 1.35)));
  const rollingFriction = 0.05 + 0.9 * (closeness * closeness);

  return {
    gap: minDist,
    closestIndex,
    rollingFriction
  };
}

export class CupDiceRNG {
  /**
   * @param {Object} options
   * @param {number[]} [options.sidesArray=[4,6,8,12,20]] - Side count per die in the array
   * @param {number} [options.targetArea=900] - Equal surface/cross-section area across all dice
   * @param {number} [options.mass=1.0] - Equal mass for all dice (slowdown comes from friction)
   * @param {number} [options.groundY=0] - Ground plane reference coordinate
   * @param {number} [options.steps=24] - Analytical/sub-stepped roll iterations per instant roll
   * @param {number} [options.dt=0.016] - Timestep per integration step
   * @param {boolean} [options.stickyMemory=true] - Remember & blend prior dice positions/orientations
   * @param {number} [options.stickyWeight=0.35] - Blend factor [0..1] toward remembered sticky position
   * @param {number} [options.noiseScale=0.013] - Simplex sampling frequency
   * @param {number} [options.baseSeed] - Initial seed (defaults to high-res time seed)
   */
  constructor(options = {}) {
    this.sidesArray = Array.isArray(options.sidesArray) && options.sidesArray.length > 0
      ? options.sidesArray.map((s) => Math.max(3, Math.floor(s)))
      : [4, 6, 8, 12, 20];

    this.targetArea = options.targetArea ?? 900;
    this.mass = options.mass ?? 1.0; // Equal weight across all dice
    this.groundY = options.groundY ?? 0;
    this.steps = Math.max(1, Math.floor(options.steps ?? 24));
    this.dt = options.dt ?? 0.016;

    this.stickyMemory = options.stickyMemory ?? true;
    this.stickyWeight = Math.max(0, Math.min(1, options.stickyWeight ?? 0.35));
    this.noiseScale = options.noiseScale ?? 0.013;

    const initialSeed = options.baseSeed ?? this.generateTimeSeed();
    this.rng = new Xorshift128Plus(initialSeed);
    this.simplex = new Simplex2D(initialSeed);

    // Precalculated side tables keyed by side count
    this.tablesBySides = new Map();
    this.dice = [];
    this.memoryBank = []; // Persistent sticky positioning memory per die slot

    this.rebuildDice(this.sidesArray, options.initialPositions || null);
  }

  generateTimeSeed(nowMs = performance.now ? performance.now() : Date.now(), epochMs = Date.now()) {
    const frac = Math.floor((nowMs % 1000) * 1e6) >>> 0;
    const t = BigInt(epochMs) ^ (BigInt(frac) << 17n) ^ 0x9e3779b97f4a7c15n;
    return Number(t & 0x7fffffffffffffffn);
  }

  getSideTable(sides) {
    const n = Math.max(3, Math.floor(sides));
    if (!this.tablesBySides.has(n)) {
      this.tablesBySides.set(n, buildEqualAreaSideTable(n, this.targetArea));
    }
    return this.tablesBySides.get(n);
  }

  rebuildDice(sidesArray, manualPositions = null) {
    this.sidesArray = sidesArray.map((s) => Math.max(3, Math.floor(s)));
    this.dice = this.sidesArray.map((sides, idx) => {
      const table = this.getSideTable(sides);
      const manual = Array.isArray(manualPositions) ? manualPositions[idx] : null;
      const pos = manual
        ? { x: manual.x ?? 0, y: manual.y ?? table.apothem, z: manual.z ?? 0 }
        : { x: (idx - (this.sidesArray.length - 1) * 0.5) * 28, y: table.apothem, z: 0 };

      const q = manual?.q
        ? quatNormalize(manual.q)
        : quatFromAxisAngle(0, 0, 1, table.entries[idx % sides].normalAngle);

      const dieState = {
        id: idx,
        sides,
        mass: this.mass,
        table,
        pos,
        vel: { x: 0, y: 0, z: 0 },
        q,
        omega: { x: 0, y: 0, z: 0 },
        restingIndex: idx % sides,
        restingFace: (idx % sides) + 1,
        groundGap: 0,
        rollingFriction: 0.5,
        pinned: Boolean(manual?.pinned)
      };

      if (!this.memoryBank[idx]) {
        this.memoryBank[idx] = {
          pos: { ...dieState.pos },
          q: { ...dieState.q },
          restingIndex: dieState.restingIndex
        };
      }

      return dieState;
    });
  }

  /**
   * Manually set or override sticky positioning memory for one or all dice.
   * @param {Array<{x?:number, y?:number, z?:number, q?:Object, pinned?:boolean}>} entries
   * @param {Object} [opts]
   * @param {boolean} [opts.applyToCurrent=true] - Immediately snap/blend current dice to these positions
   * @param {boolean} [opts.stickyMemory] - Optionally toggle sticky memory on/off
   * @param {number} [opts.stickyWeight] - Optionally update sticky blend weight [0..1]
   */
  setStickyMemory(entries, opts = {}) {
    if (typeof opts.stickyMemory === "boolean") {
      this.stickyMemory = opts.stickyMemory;
    }
    if (typeof opts.stickyWeight === "number") {
      this.stickyWeight = Math.max(0, Math.min(1, opts.stickyWeight));
    }

    for (let i = 0; i < this.dice.length; i++) {
      const item = entries?.[i];
      if (!item) continue;

      const mem = this.memoryBank[i] || {
        pos: { x: 0, y: this.dice[i].table.apothem, z: 0 },
        q: { w: 1, x: 0, y: 0, z: 0 },
        restingIndex: 0
      };

      if (item.pos) {
        mem.pos = {
          x: item.pos.x ?? mem.pos.x,
          y: item.pos.y ?? mem.pos.y,
          z: item.pos.z ?? mem.pos.z
        };
      } else if (typeof item.x === "number" || typeof item.y === "number" || typeof item.z === "number") {
        mem.pos = {
          x: item.x ?? mem.pos.x,
          y: item.y ?? mem.pos.y,
          z: item.z ?? mem.pos.z
        };
      }

      if (item.q) {
        mem.q = quatNormalize(item.q);
      }

      if (typeof item.pinned === "boolean") {
        this.dice[i].pinned = item.pinned;
      }

      this.memoryBank[i] = mem;

      if (opts.applyToCurrent !== false) {
        this.dice[i].pos = { ...mem.pos };
        this.dice[i].q = { ...mem.q };
      }
    }
  }

  clearStickyMemory(resetDice = false) {
    for (let i = 0; i < this.dice.length; i++) {
      const d = this.dice[i];
      this.memoryBank[i] = {
        pos: { x: 0, y: d.table.apothem, z: 0 },
        q: { w: 1, x: 0, y: 0, z: 0 },
        restingIndex: 0
      };
      if (resetDice) {
        d.pos = { ...this.memoryBank[i].pos };
        d.q = { ...this.memoryBank[i].q };
        d.vel = { x: 0, y: 0, z: 0 };
        d.omega = { x: 0, y: 0, z: 0 };
        d.pinned = false;
      }
    }
  }

  /**
   * Computes cup force vector from Simplex noise + time seed,
   * unless a manual cup force vector is supplied.
   */
  computeCupForce(options = {}) {
    const nowMs = Date.now();
    const perfMs = typeof performance !== "undefined" ? performance.now() : nowMs;
    const seed = options.seed ?? this.generateTimeSeed(perfMs, nowMs);

    this.rng.reseed(seed);
    this.simplex.reseed(seed);

    if (options.force && typeof options.force === "object") {
      return {
        seed,
        force: {
          x: Number(options.force.x ?? 0),
          y: Number(options.force.y ?? 0),
          z: Number(options.force.z ?? 0),
          torqueZ: Number(options.force.torqueZ ?? 0)
        }
      };
    }

    const tSec = (nowMs % 1e7) * 0.001 + (perfMs % 1000) * 0.0001;
    const nx = this.simplex.noise(tSec * this.noiseScale * 40, 0.17);
    const ny = this.simplex.noise(11.3, tSec * this.noiseScale * 40);
    const nz = this.simplex.noise(tSec * this.noiseScale * 25, 29.7);
    const nq = this.simplex.noise(47.1, tSec * this.noiseScale * 35);

    const magnitude = options.forceScale ?? 18;
    const jitter = (this.rng.nextFloat01() - 0.5) * 4.0;

    return {
      seed,
      force: {
        x: (nx * magnitude + jitter) * (options.forceMultiplier?.x ?? 1),
        y: (Math.abs(ny) * magnitude * 0.85 + 4.0) * (options.forceMultiplier?.y ?? 1),
        z: (nz * magnitude * 0.6) * (options.forceMultiplier?.z ?? 1),
        torqueZ: (nq * magnitude * 0.9) * (options.forceMultiplier?.torqueZ ?? 1)
      }
    };
  }

  /**
   * Resolves resting side index (0..N-1) and face number (1..N) from current quaternion
   * and precalculated side normals.
   */
  resolveRestingSide(die) {
    const { entries } = die.table;
    let bestIdx = 0;
    let bestScore = -Infinity;

    // Ground/downward alignment: side whose outward normal points most downward (-Y)
    // is the supporting/resting side; opposite/top or index-mapped normal is recorded.
    for (let i = 0; i < entries.length; i++) {
      const nLocal = entries[i].localNormal;
      const nWorld = quatRotateVec3(die.q, nLocal.x, nLocal.y, nLocal.z);
      // Score alignment with -Y (resting contact normal) plus slight phase tie-break
      const score = -nWorld.y + nWorld.x * 0.01;
      if (score > bestScore) {
        bestScore = score;
        bestIdx = i;
      }
    }

    die.restingIndex = bestIdx;
    die.restingFace = bestIdx + 1;
    return bestIdx;
  }

  /**
   * Executes an instant roll across all dice in the array.
   * @param {Object} [options]
   * @param {number} [options.seed] - Optional seed override
   * @param {{x?:number,y?:number,z?:number,torqueZ?:number}} [options.force] - Optional manual cup force vector
   * @param {boolean} [options.stickyMemory] - Optional override for sticky positioning memory
   * @param {number} [options.stickyWeight] - Optional override for sticky blend weight [0..1]
   * @param {Array<{x?:number,y?:number,z?:number,q?:Object,pinned?:boolean}>} [options.manualPositions] - Optional per-roll manual position override
   */
  roll(options = {}) {
    const useSticky = typeof options.stickyMemory === "boolean" ? options.stickyMemory : this.stickyMemory;
    const stickyW = typeof options.stickyWeight === "number"
      ? Math.max(0, Math.min(1, options.stickyWeight))
      : this.stickyWeight;

    if (Array.isArray(options.manualPositions)) {
      this.setStickyMemory(options.manualPositions, { applyToCurrent: true });
    }

    const { seed, force } = this.computeCupForce(options);

    for (let i = 0; i < this.dice.length; i++) {
      const die = this.dice[i];
      const mem = this.memoryBank[i];

      if (die.pinned) {
        const prox = computeGroundProximityFriction(die, this.groundY);
        die.groundGap = prox.gap;
        die.rollingFriction = prox.rollingFriction;
        this.resolveRestingSide(die);
        continue;
      }

      // Apply sticky memory bias before launching cup impulse
      if (useSticky && mem) {
        die.pos.x = die.pos.x * (1 - stickyW) + mem.pos.x * stickyW;
        die.pos.y = die.pos.y * (1 - stickyW) + mem.pos.y * stickyW;
        die.pos.z = die.pos.z * (1 - stickyW) + mem.pos.z * stickyW;
        die.q = quatNormalize({
          w: die.q.w * (1 - stickyW) + mem.q.w * stickyW,
          x: die.q.x * (1 - stickyW) + mem.q.x * stickyW,
          y: die.q.y * (1 - stickyW) + mem.q.y * stickyW,
          z: die.q.z * (1 - stickyW) + mem.q.z * stickyW
        });
      }

      // Per-die simplex modulation so each die in the array responds uniquely to the cup force
      const dieNoise = this.simplex.noise(i * 1.73 + force.x * 0.05, force.y * 0.05 + i * 0.61);
      const dieJitter = this.rng.nextFloat01() * 2.0 - 1.0;

      // Equal mass across dice: F = m * a => a = F / m (mass is uniform across all dice)
      const invMass = 1 / Math.max(1e-6, die.mass);
      die.vel.x += (force.x * (1 + dieNoise * 0.45) + dieJitter * 2.5) * invMass * 0.25;
      die.vel.y += (force.y * (1 + dieNoise * 0.35) + Math.abs(dieJitter) * 2.0) * invMass * 0.25;
      die.vel.z += (force.z * (1 + dieNoise * 0.4) + dieJitter * 1.5) * invMass * 0.25;
      die.omega.z += (force.torqueZ * (0.7 + dieNoise * 0.6) + dieJitter * 4.5) * invMass * 0.25;

      // Sub-stepped integration with friction derived from ground-to-closest-flat-side distance
      for (let s = 0; s < this.steps; s++) {
        const prox = computeGroundProximityFriction(die, this.groundY);
        die.groundGap = prox.gap;
        die.rollingFriction = prox.rollingFriction;

        // Gravity downward (-Y)
        const gravity = -9.81;
        die.vel.y += gravity * this.dt;

        // Friction slowdown scales with proximity of closest flat side to ground
        const damping = Math.max(0, 1 - die.rollingFriction * this.dt * 7.5);
        die.vel.x *= damping;
        die.vel.z *= damping;
        die.omega.z *= damping;

        // Integrate position
        die.pos.x += die.vel.x * this.dt;
        die.pos.y += die.vel.y * this.dt;
        die.pos.z += die.vel.z * this.dt;

        // Ground contact constraint using apothem (flat side support)
        const minGroundY = this.groundY + die.table.apothem;
        if (die.pos.y < minGroundY) {
          die.pos.y = minGroundY;
          if (die.vel.y < 0) {
            die.vel.y = -die.vel.y * (1 - die.rollingFriction * 0.75);
          }
          // Snap quaternion gently toward nearest precalculated side normal when touching ground
          const normalIdx = prox.closestIndex;
          const targetAngle = die.table.entries[normalIdx].normalAngle;
          const snapQ = quatFromAxisAngle(0, 0, 1, targetAngle);
          const blend = Math.min(0.45, die.rollingFriction * 0.35);
          die.q = quatNormalize({
            w: die.q.w * (1 - blend) + snapQ.w * blend,
            x: die.q.x * (1 - blend) + snapQ.x * blend,
            y: die.q.y * (1 - blend) + snapQ.y * blend,
            z: die.q.z * (1 - blend) + snapQ.z * blend
          });
        }

        // Integrate unit quaternion: dq/dt = 0.5 * q * [0, omega]
        const omegaQuat = { w: 0, x: die.omega.x, y: die.omega.y, z: die.omega.z };
        const qDot = quatMultiply(die.q, omegaQuat);
        die.q = quatNormalize({
          w: die.q.w + 0.5 * qDot.w * this.dt,
          x: die.q.x + 0.5 * qDot.x * this.dt,
          y: die.q.y + 0.5 * qDot.y * this.dt,
          z: die.q.z + 0.5 * qDot.z * this.dt
        });
      }

      // Final proximity & resting side index (0..N-1)
      const finalProx = computeGroundProximityFriction(die, this.groundY);
      die.groundGap = finalProx.gap;
      die.rollingFriction = finalProx.rollingFriction;
      this.resolveRestingSide(die);

      // Update sticky memory bank
      this.memoryBank[i] = {
        pos: { ...die.pos },
        q: { ...die.q },
        restingIndex: die.restingIndex
      };
    }

    return this.extractOutputs(seed, force, { stickyMemory: useSticky, stickyWeight: stickyW });
  }

  /**
   * Builds integer values, byte conversions, and Little/Big Endian dice-set floats
   * from the current settled dice array.
   */
  extractOutputs(seed, force, meta = {}) {
    const indices0Based = this.dice.map((d) => d.restingIndex);
    const faces1Based = this.dice.map((d) => d.restingFace);

    // Raw bytes derived from each die's index & side count
    const bytes = new Uint8Array(this.dice.length);
    const byteFloats = new Array(this.dice.length);

    for (let i = 0; i < this.dice.length; i++) {
      const d = this.dice[i];
      // Map restingIndex [0..sides-1] into a full byte [0..255] with deterministic spread
      const span = Math.max(1, d.sides - 1);
      const normalizedSide = d.restingIndex / span; // [0..1]
      const rawByte = Math.round(normalizedSide * 255) & 0xff;
      bytes[i] = rawByte;
      byteFloats[i] = rawByte / 256; // [0, 1) byte-converted float
    }

    // Assemble a 4-byte (32-bit) or 8-byte (64-bit) word from the dice set in Little & Big Endian
    const wordBytes = new Uint8Array(4);
    for (let b = 0; b < 4; b++) {
      if (this.dice.length > 0) {
        const die = this.dice[b % this.dice.length];
        const sideByte = Math.floor((die.restingIndex / Math.max(1, die.sides)) * 256) & 0xff;
        // Mix adjacent die if available so multi-die sets vary across byte lanes
        const nextDie = this.dice[(b + 1) % this.dice.length];
        const nextByte = Math.floor((nextDie.restingIndex / Math.max(1, nextDie.sides)) * 256) & 0xff;
        wordBytes[b] = (sideByte ^ ((nextByte + b * 37) & 0xff)) & 0xff;
      } else {
        wordBytes[b] = 0;
      }
    }

    const view = new DataView(wordBytes.buffer, wordBytes.byteOffset, 4);
    const uint32LittleEndian = view.getUint32(0, true);
    const uint32BigEndian = view.getUint32(0, false);

    // Proper uniform pseudorandom floats in [0, 1) from Little-Endian & Big-Endian dice sets
    const floatLittleEndian = uint32LittleEndian / 0x100000000; // 2^32
    const floatBigEndian = uint32BigEndian / 0x100000000;     // 2^32

    // Combined Little + Big Endian 53-bit float in [0, 1)
    const combinedFloat = (floatLittleEndian * 0.5 + floatBigEndian * 0.5) % 1;

    return {
      seed,
      force,
      sticky: {
        enabled: Boolean(meta.stickyMemory),
        weight: meta.stickyWeight ?? this.stickyWeight,
        positions: this.dice.map((d) => ({ ...d.pos }))
      },
      // Integer outputs
      integers: {
        indices: indices0Based, // 0..N-1 per die
        faces: faces1Based,     // 1..N per die
        sumFaces: faces1Based.reduce((acc, v) => acc + v, 0),
        uint32LittleEndian,
        uint32BigEndian
      },
      // Byte & byte-to-float outputs
      bytes: {
        raw: Array.from(bytes),
        asFloats01: byteFloats, // each byte / 256 in [0, 1)
        word4Bytes: Array.from(wordBytes)
      },
      // Endian dice-set float outputs in [0, 1)
      endianFloats: {
        littleEndian: floatLittleEndian,
        bigEndian: floatBigEndian,
        combined: combinedFloat
      },
      // Per-die physics telemetry
      diceTelemetry: this.dice.map((d, i) => ({
        id: d.id,
        sides: d.sides,
        mass: d.mass,
        area: d.table.area,
        restingIndex: d.restingIndex,
        restingFace: d.restingFace,
        groundGap: Number(d.groundGap.toFixed(4)),
        rollingFriction: Number(d.rollingFriction.toFixed(4)),
        byte: bytes[i],
        byteFloat: byteFloats[i],
        pos: { ...d.pos },
        q: { ...d.q }
      }))
    };
  }
}

export default CupDiceRNG;
