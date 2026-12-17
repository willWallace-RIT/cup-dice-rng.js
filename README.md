# `CupDiceRNG`

A zero-dependency JavaScript library for fast, physics-inspired dice-in-cup pseudorandom number generation. It combines 2D Simplex noise and time-seeded `xorshift128+` state with sticky positioning memory, equal-area polygon dice, unit quaternion rotation, precalculated side normals/indices, and ground-to-closest-flat-side rolling friction.

## Key Features

* **Simplex + Time-Seeded Cup Force**: Derives a 3D force vector and Z-torque from 2D Simplex noise and a high-resolution time seed, or accepts a manual `force` vector and `seed` override on any roll.
* **Sticky Dice Positioning Memory**: Remembers and blends prior positions, orientations, and resting indices across rolls (`stickyMemory`, `stickyWeight`), with support for manual position overrides, pinning (`pinned: true`), and clearing memory.
* **Equal-Area Dice Array**: Normalizes dice of varying side counts (`N >= 3`, e.g., `[4, 6, 8, 12, 20]`) to a shared target area (`targetArea`) by computing circumradius $R = \sqrt{\frac{2A}{N \sin(2\pi/N)}}$ and apothem $a = R \cos(\pi/N)$.
* **Quaternion Orientation & Precalculated Side Tables**: Integrates unit quaternions ($\dot{q} = \frac{1}{2} q \otimes [0, \vec{\omega}]$) and looks up resting side indices (`0..N-1`) and face numbers (`1..N`) from precalculated per-side angles, midpoints, and outward normals.
* **Ground-Proximity Rolling Friction & Equal Mass**: Assigns equal mass (`mass`) to all dice so slowdown is driven by rolling friction calculated from the distance between the ground plane (`groundY`) and each die's closest flat side.
* **Multiple RNG Output Formats**: Produces integer indices/faces, face sums, raw bytes, per-byte floats in `[0, 1)`, and 32-bit Little-Endian / Big-Endian dice-set floats in `[0, 1)`.

## Installation & Import

Place `cup-dice-rng.js` in your project and import `CupDiceRNG` as an ES module:

```javascript
import { CupDiceRNG } from "./cup-dice-rng.js";
```

## Quick Start

```javascript
import { CupDiceRNG } from "./cup-dice-rng.js";

const cup = new CupDiceRNG({
  sidesArray: [4, 6, 8, 12, 20],
  targetArea: 900,
  mass: 1.0,
  stickyMemory: true,
  stickyWeight: 0.35
});

const result = cup.roll();

console.log("Faces (1..N):", result.integers.faces);
console.log("Indices (0..N-1):", result.integers.indices);
console.log("Byte floats [0,1):", result.bytes.asFloats01);
console.log("Little-Endian float:", result.endianFloats.littleEndian);
console.log("Big-Endian float:", result.endianFloats.bigEndian);
```

## Constructor Options

| Option | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `sidesArray` | `number[]` | `[4, 6, 8, 12, 20]` | Side count (`>= 3`) for each die in the array |
| `targetArea` | `number` | `900` | Shared area across all dice in the array |
| `mass` | `number` | `1.0` | Equal mass applied to every die |
| `groundY` | `number` | `0` | Ground plane Y coordinate |
| `steps` | `number` | `20` | Sub-steps integrated per `roll()` call |
| `dt` | `number` | `0.016` | Time step per integration sub-step |
| `stickyMemory` | `boolean` | `true` | Enables blending toward remembered positions/orientations |
| `stickyWeight` | `number` | `0.35` | Blend factor in `[0, 1]` toward sticky memory |
| `noiseScale` | `number` | `0.013` | Frequency scale for Simplex force sampling |
| `baseSeed` | `number` | Time-derived | Initial seed for `Xorshift128Plus` and `Simplex2D` |
| `initialPositions` | `Array` | `null` | Optional initial `{ x, y, z, q, pinned }` entries per die |

## API Reference

### `cup.roll(options?)`

Runs an instant multi-step roll across all dice and returns the extracted outputs.

* `options.seed` (`number`): Overrides the time-based seed for this roll.
* `options.force` (`{ x?, y?, z?, torqueZ? }`): Overrides Simplex + time-seeded cup force with a manual vector.
* `options.forceScale` (`number`, default `18`): Scales Simplex force magnitude when `force` is not manually provided.
* `options.stickyMemory` (`boolean`): Overrides `cup.stickyMemory` for this roll.
* `options.stickyWeight` (`number`): Overrides `cup.stickyWeight` in `[0, 1]` for this roll.
* `options.manualPositions` (`Array`): Applies manual `{ x, y, z, q, pinned }` overrides before stepping.

```javascript
const manualRoll = cup.roll({
  force: { x: 24, y: 14, z: -6, torqueZ: 18 },
  stickyWeight: 0.6,
  manualPositions: [
    { x: -40, y: 18, pinned: false },
    { x: -16, y: 20, pinned: true }
  ]
});
```

### `cup.setStickyMemory(entries, opts?)`

Updates stored sticky memory for individual dice slots.

* `entries`: Array of objects supporting `pos` (or `x`, `y`, `z`), `q` (`{ w, x, y, z }`), and `pinned` (`boolean`).
* `opts.applyToCurrent` (`boolean`, default `true`): Applies updated memory directly to active die state.
* `opts.stickyMemory` (`boolean`): Optional toggle for persistent sticky memory.
* `opts.stickyWeight` (`number`): Optional update to sticky blend weight in `[0, 1]`.

### `cup.clearStickyMemory(resetDice = false)`

Resets stored sticky memory slots to default values, and optionally resets live die positions, velocities, angular velocities, and `pinned` flags when `resetDice` is `true`.

### `cup.rebuildDice(sidesArray, manualPositions = null)`

Rebuilds the dice array with new side counts (`>= 3`), reusing precalculated side tables for each unique side count.

## Roll Output Structure

Each call to `cup.roll()` returns an object with:

* `seed` & `force`: The resolved seed and `{ x, y, z, torqueZ }` cup force vector used for the roll.
* `sticky`: `{ enabled, weight, positions }` snapshot of sticky settings and resulting die positions.
* `integers`:
  * `indices`: `0..N-1` resting side index per die.
  * `faces`: `1..N` resting face number per die.
  * `sumFaces`: Sum of all `faces` values.
  * `uint32LittleEndian` & `uint32BigEndian`: 32-bit unsigned integers assembled from a 4-byte word derived from the dice set.
* `bytes`:
  * `raw`: Array of `0..255` byte values mapped from each die's resting index.
  * `asFloats01`: Each byte divided by `256` to produce values in `[0, 1)`.
  * `word4Bytes`: The 4 bytes used to construct the 32-bit endian integers.
* `endianFloats`:
  * `littleEndian`: `uint32LittleEndian / 2^32` in `[0, 1)`.
  * `bigEndian`: `uint32BigEndian / 2^32` in `[0, 1)`.
  * `combined`: Combined `[0, 1)` value blending `littleEndian` and `bigEndian`.
* `diceTelemetry`: Per-die breakdown containing `id`, `sides`, `mass`, `area`, `restingIndex`, `restingFace`, `groundGap`, `rollingFriction`, `byte`, `byteFloat`, `pos`, and `q`.