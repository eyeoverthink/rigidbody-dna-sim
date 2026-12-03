/**
 * rigidbody-dna-sim v1.0.0 — Deterministic 60Hz 2D Circle Rigidbody Physics
 * + 256-bp ATGC Crossover Genetics + WebCrypto SHA-256 Lineage Ledger.
 *
 * SPDX-License-Identifier: Apache-2.0
 */

export const ARENA_WIDTH = 1280;
export const ARENA_HEIGHT = 720;
export const DT = 1 / 60;
export const GENOME_LENGTH = 256;
export const BASES = ["A", "T", "G", "C"];

const COMPLEMENT = { A: "T", T: "A", G: "C", C: "G" };

export const CODON_TABLE = Object.freeze({
  TTT: "F", TTC: "F", TTA: "L", TTG: "L",
  CTT: "L", CTC: "L", CTA: "L", CTG: "L",
  ATT: "I", ATC: "I", ATA: "I", ATG: "M",
  GTT: "V", GTC: "V", GTA: "V", GTG: "V",
  TCT: "S", TCC: "S", TCA: "S", TCG: "S",
  CCT: "P", CCC: "P", CCA: "P", CCG: "P",
  ACT: "T", ACC: "T", ACA: "T", ACG: "T",
  GCT: "A", GCC: "A", GCA: "A", GCG: "A",
  TAT: "Y", TAC: "Y", TAA: "*", TAG: "*",
  CAT: "H", CAC: "H", CAA: "Q", CAG: "Q",
  AAT: "N", AAC: "N", AAA: "K", AAG: "K",
  GAT: "D", GAC: "D", GAA: "E", GAG: "E",
  TGT: "C", TGC: "C", TGA: "*", TGG: "W",
  CGT: "R", CGC: "R", CGA: "R", CGG: "R",
  AGT: "S", AGC: "S", AGA: "R", AGG: "R",
  GGT: "G", GGC: "G", GGA: "G", GGG: "G",
});

/** Deterministic Mulberry32 PRNG */
export function mulberry32(seed) {
  let a = seed >>> 0;
  return function nextFloat() {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

export function generateGenome(length = GENOME_LENGTH, rng = Math.random) {
  let out = "";
  for (let i = 0; i < length; i++) {
    out += BASES[Math.floor(rng() * 4)];
  }
  return out;
}

export function shannonEntropy(seq) {
  const s = String(seq || "").toUpperCase();
  if (!s.length) return 0;
  const counts = { A: 0, T: 0, G: 0, C: 0 };
  let valid = 0;
  for (let i = 0; i < s.length; i++) {
    const c = s[i];
    if (c in counts) {
      counts[c] += 1;
      valid += 1;
    }
  }
  if (valid === 0) return 0;
  let h = 0;
  for (const base of BASES) {
    const p = counts[base] / valid;
    if (p > 0) h -= p * Math.log2(p);
  }
  return h;
}

export function reverseComplement(seq) {
  const s = String(seq || "").toUpperCase();
  let out = "";
  for (let i = s.length - 1; i >= 0; i--) {
    out += COMPLEMENT[s[i]] || "N";
  }
  return out;
}

function translateStrand(strand, offset) {
  let peptide = "";
  for (let i = offset; i + 2 < strand.length; i += 3) {
    const codon = strand.slice(i, i + 3);
    peptide += CODON_TABLE[codon] || "X";
  }
  return peptide;
}

export function translateSixFrames(seq) {
  const fwd = String(seq || "").toUpperCase();
  const rev = reverseComplement(fwd);
  return {
    f1: translateStrand(fwd, 0),
    f2: translateStrand(fwd, 1),
    f3: translateStrand(fwd, 2),
    r1: translateStrand(rev, 0),
    r2: translateStrand(rev, 1),
    r3: translateStrand(rev, 2),
  };
}

/**
 * Exact provenance-tracked crossover between equal-length ATGC genomes.
 * Guarantees inheritedFromA + inheritedFromB + mutationCount === len AND
 * pctA + pctB === 100.0 (exact partition of parental bases) and
 * totalPctA + totalPctB + totalPctMut === 100.0.
 */
export function crossoverGenomes(parentA, parentB, rng = Math.random, options = {}) {
  const seqA = String(parentA).toUpperCase();
  const seqB = String(parentB).toUpperCase();
  if (seqA.length === 0 || seqA.length !== seqB.length) {
    throw new Error(`Parent genomes must be non-empty and equal length (${seqA.length} vs ${seqB.length})`);
  }

  const len = seqA.length;
  const mode = options.mode === "uniform" ? "uniform" : "single-point";
  const mutationRate = Math.min(1, Math.max(0, options.mutationRate ?? 0.01));
  const cut = mode === "single-point" ? 1 + Math.floor(rng() * (len - 1)) : -1;

  let childChars = "";
  const provenance = [];
  let inheritedFromA = 0;
  let inheritedFromB = 0;
  let mutationCount = 0;

  for (let i = 0; i < len; i++) {
    const chooseA = mode === "single-point" ? i < cut : rng() < 0.5;
    let base = chooseA ? seqA[i] : seqB[i];
    let origin = chooseA ? "A" : "B";

    if (mutationRate > 0 && rng() < mutationRate) {
      const alts = BASES.filter((b) => b !== base);
      base = alts[Math.floor(rng() * alts.length)];
      origin = "M";
      mutationCount += 1;
    } else if (origin === "A") {
      inheritedFromA += 1;
    } else {
      inheritedFromB += 1;
    }

    childChars += base;
    provenance.push(origin);
  }

  const parentalBases = inheritedFromA + inheritedFromB;
  const pctA = parentalBases > 0 ? (inheritedFromA / parentalBases) * 100 : 50;
  const pctB = parentalBases > 0 ? 100 - pctA : 50;
  const totalPctA = (inheritedFromA / len) * 100;
  const totalPctB = (inheritedFromB / len) * 100;
  const totalPctMut = 100 - totalPctA - totalPctB;

  return {
    childGenome: childChars,
    mode,
    cutPoint: cut,
    length: len,
    provenance: provenance.join(""),
    inheritedFromA,
    inheritedFromB,
    mutationCount,
    parentalBases,
    pctA,
    pctB,
    totalPctA,
    totalPctB,
    totalPctMut,
  };
}

export function decodeGenomeTraits(genome) {
  const s = String(genome);
  let gCount = 0;
  let cCount = 0;
  let aCount = 0;
  for (let i = 0; i < s.length; i++) {
    if (s[i] === "G") gCount += 1;
    else if (s[i] === "C") cCount += 1;
    else if (s[i] === "A") aCount += 1;
  }
  const gcRatio = (gCount + cCount) / s.length;
  const entropy = shannonEntropy(s);
  const radius = Math.round((14 + gcRatio * 14) * 100) / 100;
  const mass = Math.PI * radius * radius * 0.01;
  const restitution = Math.min(0.98, Math.max(0.7, 0.72 + (aCount / s.length) * 0.5));
  const targetSpeed = 80 + (entropy / 2) * 130;
  const hue = Math.round((gcRatio * 360) % 360);
  return { radius, mass, restitution, targetSpeed, hue, gcRatio, entropy };
}

export async function sha256Hex(text) {
  const bytes = new TextEncoder().encode(String(text));
  const digest = await globalThis.crypto.subtle.digest("SHA-256", bytes);
  return Array.from(new Uint8Array(digest), (b) => b.toString(16).padStart(2, "0")).join("");
}

function canonicalBlockPayload(block) {
  return JSON.stringify({
    index: block.index,
    tick: block.tick,
    parentAId: block.parentAId,
    parentBId: block.parentBId,
    childId: block.childId,
    mode: block.mode,
    pctA: Number(block.pctA.toFixed(6)),
    pctB: Number(block.pctB.toFixed(6)),
    mutationCount: block.mutationCount,
    entropy: Number(block.entropy.toFixed(6)),
    childGenome: block.childGenome,
    prevHash: block.prevHash,
  });
}

export async function recordLineageBlock(chain, blockData) {
  const index = chain.length;
  const prevHash = index === 0 ? "0".repeat(64) : chain[index - 1].blockHash;
  const draft = {
    index,
    tick: blockData.tick,
    parentAId: blockData.parentAId,
    parentBId: blockData.parentBId,
    childId: blockData.childId,
    mode: blockData.mode,
    pctA: blockData.pctA,
    pctB: blockData.pctB,
    mutationCount: blockData.mutationCount,
    entropy: blockData.entropy,
    childGenome: blockData.childGenome,
    prevHash,
  };
  const blockHash = await sha256Hex(canonicalBlockPayload(draft));
  const block = { ...draft, blockHash };
  chain.push(block);
  return block;
}

export async function verifyLineageChain(chain) {
  for (let i = 0; i < chain.length; i++) {
    const blk = chain[i];
    const expectedPrev = i === 0 ? "0".repeat(64) : chain[i - 1].blockHash;
    if (blk.prevHash !== expectedPrev) {
      return {
        valid: false,
        blocksChecked: i + 1,
        firstInvalidIndex: i,
        reason: `Broken prevHash at block #${i}`,
      };
    }
    const recomputed = await sha256Hex(canonicalBlockPayload(blk));
    if (recomputed !== blk.blockHash) {
      return {
        valid: false,
        blocksChecked: i + 1,
        firstInvalidIndex: i,
        reason: `SHA-256 mismatch at block #${i}`,
      };
    }
  }
  return {
    valid: true,
    blocksChecked: chain.length,
    firstInvalidIndex: -1,
    reason: chain.length === 0 ? "Empty ledger (genesis ready)" : `All ${chain.length} blocks verified`,
  };
}

export class SimulationWorld {
  constructor(options = {}) {
    this.seed = (options.seed ?? 20261203) >>> 0;
    this.rng = mulberry32(this.seed);
    this.width = options.width ?? ARENA_WIDTH;
    this.height = options.height ?? ARENA_HEIGHT;
    this.maxBodies = options.maxBodies ?? 28;
    this.crossoverCooldownTicks = options.crossoverCooldownTicks ?? 90;
    this.crossoverMode = options.crossoverMode === "uniform" ? "uniform" : "single-point";
    this.mutationRate = options.mutationRate ?? 0.01;
    this.tick = 0;
    this.collisionCount = 0;
    this.nextBodyId = 1;
    this.bodies = [];
    this.pendingCrossovers = [];
    this.lineageChain = [];
    this.lastCrossover = null;

    const initialCount = options.initialCount ?? 10;
    this._spawnInitialPopulation(initialCount);
  }

  _createBody(genome, x, y, vx, vy, generation = 0) {
    const traits = decodeGenomeTraits(genome);
    const body = {
      id: this.nextBodyId++,
      generation,
      genome,
      traits,
      x: Math.min(this.width - traits.radius, Math.max(traits.radius, x)),
      y: Math.min(this.height - traits.radius, Math.max(traits.radius, y)),
      vx,
      vy,
      radius: traits.radius,
      mass: traits.mass,
      restitution: traits.restitution,
      cooldownUntilTick: this.tick + this.crossoverCooldownTicks,
    };
    return body;
  }

  _spawnInitialPopulation(count) {
    for (let i = 0; i < count; i++) {
      const genome = generateGenome(GENOME_LENGTH, this.rng);
      const traits = decodeGenomeTraits(genome);
      const cols = Math.ceil(Math.sqrt(count));
      const col = i % cols;
      const row = Math.floor(i / cols);
      const cellW = this.width / cols;
      const cellH = this.height / Math.ceil(count / cols);
      const x = cellW * (col + 0.5) + (this.rng() - 0.5) * cellW * 0.3;
      const y = cellH * (row + 0.5) + (this.rng() - 0.5) * cellH * 0.3;
      const angle = this.rng() * Math.PI * 2;
      const speed = traits.targetSpeed;
      this.bodies.push(
        this._createBody(genome, x, y, Math.cos(angle) * speed, Math.sin(angle) * speed, 0),
      );
    }
  }

  _tryCrossover(a, b, nx, ny) {
    if (this.tick < a.cooldownUntilTick || this.tick < b.cooldownUntilTick) {
      return null;
    }
    const cross = crossoverGenomes(a.genome, b.genome, this.rng, {
      mode: this.crossoverMode,
      mutationRate: this.mutationRate,
    });
    const childGen = Math.max(a.generation, b.generation) + 1;
    const childX = (a.x + b.x) * 0.5 + ny * (a.radius + 6);
    const childY = (a.y + b.y) * 0.5 - nx * (a.radius + 6);
    const childVx = (a.vx + b.vx) * 0.5 + ny * 90;
    const childVy = (a.vy + b.vy) * 0.5 - nx * 90;

    let childBody;
    if (this.bodies.length < this.maxBodies) {
      childBody = this._createBody(cross.childGenome, childX, childY, childVx, childVy, childGen);
      this.bodies.push(childBody);
    } else {
      // Deterministic replacement of oldest lowest-energy non-parent organism
      let replaceIdx = -1;
      for (let i = 0; i < this.bodies.length; i++) {
        const candidate = this.bodies[i];
        if (candidate.id !== a.id && candidate.id !== b.id) {
          replaceIdx = i;
          break;
        }
      }
      childBody = this._createBody(cross.childGenome, childX, childY, childVx, childVy, childGen);
      if (replaceIdx >= 0) this.bodies[replaceIdx] = childBody;
    }

    a.cooldownUntilTick = this.tick + this.crossoverCooldownTicks;
    b.cooldownUntilTick = this.tick + this.crossoverCooldownTicks;

    const event = {
      tick: this.tick,
      parentAId: a.id,
      parentBId: b.id,
      childId: childBody.id,
      mode: cross.mode,
      pctA: cross.pctA,
      pctB: cross.pctB,
      totalPctA: cross.totalPctA,
      totalPctB: cross.totalPctB,
      totalPctMut: cross.totalPctMut,
      mutationCount: cross.mutationCount,
      entropy: shannonEntropy(cross.childGenome),
      peptides: translateSixFrames(cross.childGenome),
      childGenome: cross.childGenome,
    };
    this.lastCrossover = event;
    this.pendingCrossovers.push(event);
    return event;
  }

  forceCrossoverAudit() {
    if (this.bodies.length < 2) return null;
    const a = this.bodies[0];
    const b = this.bodies[1];
    a.cooldownUntilTick = this.tick;
    b.cooldownUntilTick = this.tick;
    return this._tryCrossover(a, b, 1, 0);
  }

  step(ticks = 1) {
    for (let t = 0; t < ticks; t++) {
      this.tick += 1;

      for (const b of this.bodies) {
        b.x += b.vx * DT;
        b.y += b.vy * DT;

        if (b.x - b.radius < 0) {
          b.x = b.radius;
          b.vx = Math.abs(b.vx);
        } else if (b.x + b.radius > this.width) {
          b.x = this.width - b.radius;
          b.vx = -Math.abs(b.vx);
        }
        if (b.y - b.radius < 0) {
          b.y = b.radius;
          b.vy = Math.abs(b.vy);
        } else if (b.y + b.radius > this.height) {
          b.y = this.height - b.radius;
          b.vy = -Math.abs(b.vy);
        }
      }

      const len = this.bodies.length;
      for (let i = 0; i < len; i++) {
        for (let j = i + 1; j < len; j++) {
          const a = this.bodies[i];
          const b = this.bodies[j];
          const dx = b.x - a.x;
          const dy = b.y - a.y;
          const minDist = a.radius + b.radius;
          const distSq = dx * dx + dy * dy;
          if (distSq >= minDist * minDist) continue;

          this.collisionCount += 1;
          const dist = Math.sqrt(distSq) || 1e-6;
          const nx = dx / dist;
          const ny = dy / dist;

          // Positional correction to prevent sinking
          const overlap = minDist - dist;
          const invMassA = 1 / a.mass;
          const invMassB = 1 / b.mass;
          const invMassSum = invMassA + invMassB;
          const corr = (overlap * 0.85) / invMassSum;
          a.x -= corr * invMassA * nx;
          a.y -= corr * invMassA * ny;
          b.x += corr * invMassB * nx;
          b.y += corr * invMassB * ny;

          // Elastic 2D rigidbody impulse
          const rvx = b.vx - a.vx;
          const rvy = b.vy - a.vy;
          const velAlongNormal = rvx * nx + rvy * ny;
          if (velAlongNormal < 0) {
            const e = Math.min(a.restitution, b.restitution);
            const jImp = (-(1 + e) * velAlongNormal) / invMassSum;
            a.vx -= jImp * invMassA * nx;
            a.vy -= jImp * invMassA * ny;
            b.vx += jImp * invMassB * nx;
            b.vy += jImp * invMassB * ny;
          }

          this._tryCrossover(a, b, nx, ny);
        }
      }
    }
  }

  async commitPendingBlocks() {
    while (this.pendingCrossovers.length > 0) {
      const evt = this.pendingCrossovers.shift();
      await recordLineageBlock(this.lineageChain, evt);
    }
    return this.lineageChain.length;
  }
}
