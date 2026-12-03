import test from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import {
  ARENA_WIDTH,
  ARENA_HEIGHT,
  GENOME_LENGTH,
  mulberry32,
  generateGenome,
  shannonEntropy,
  translateSixFrames,
  crossoverGenomes,
  SimulationWorld,
  verifyLineageChain,
} from "../src/sim-engine.js";

const __dirname = path.dirname(fileURLToPath(import.meta.url));

test("Deterministic seed replay produces identical population and physics state", () => {
  const w1 = new SimulationWorld({ seed: 1337, initialCount: 10 });
  const w2 = new SimulationWorld({ seed: 1337, initialCount: 10 });
  w1.step(240);
  w2.step(240);

  assert.equal(w1.bodies.length, w2.bodies.length);
  assert.equal(w1.collisionCount, w2.collisionCount);
  assert.deepEqual(
    w1.bodies.map((b) => [b.id, b.genome, Number(b.x.toFixed(6)), Number(b.y.toFixed(6))]),
    w2.bodies.map((b) => [b.id, b.genome, Number(b.x.toFixed(6)), Number(b.y.toFixed(6))]),
  );

  // Also ensure src and docs copies match verbatim
  assert.equal(
    fs.readFileSync(path.join(__dirname, "../src/sim-engine.js"), "utf8"),
    fs.readFileSync(path.join(__dirname, "../docs/sim-engine.js"), "utf8"),
  );
});

test("200 randomized single-point & uniform crossovers strictly conserve pctA + pctB === 100.0", () => {
  const rng = mulberry32(424242);
  for (let i = 0; i < 200; i++) {
    const parentA = generateGenome(GENOME_LENGTH, rng);
    const parentB = generateGenome(GENOME_LENGTH, rng);
    const mode = i % 2 === 0 ? "single-point" : "uniform";
    const res = crossoverGenomes(parentA, parentB, rng, { mode, mutationRate: 0.02 });

    assert.equal(res.inheritedFromA + res.inheritedFromB + res.mutationCount, GENOME_LENGTH);
    assert.ok(Math.abs(res.pctA + res.pctB - 100.0) < 1e-9, `Expected pctA+pctB=100, got ${res.pctA + res.pctB}`);
    assert.ok(res.pctA <= 100 && res.pctB <= 100);
    assert.ok(Math.abs(res.totalPctA + res.totalPctB + res.totalPctMut - 100.0) < 1e-9);
  }
});

test("Shannon entropy bounds and standard 6-frame codon translation", () => {
  assert.equal(shannonEntropy("A".repeat(256)), 0);
  assert.equal(Number(shannonEntropy("ATGC".repeat(64)).toFixed(6)), 2.0);

  const frames = translateSixFrames("ATGGCCAAATAG");
  assert.equal(frames.f1, "MAK*");
  assert.equal(typeof frames.r1, "string");
  assert.equal(Object.keys(frames).length, 6);
});

test("600-tick rigidbody physics stability & SHA-256 lineage chain verification + tamper rejection", async () => {
  const world = new SimulationWorld({ seed: 98765, initialCount: 14 });
  world.step(600);
  world.forceCrossoverAudit();
  await world.commitPendingBlocks();

  for (const b of world.bodies) {
    assert.ok(Number.isFinite(b.x) && Number.isFinite(b.y));
    assert.ok(Number.isFinite(b.vx) && Number.isFinite(b.vy));
    assert.ok(b.x >= b.radius - 1e-6 && b.x <= ARENA_WIDTH - b.radius + 1e-6);
    assert.ok(b.y >= b.radius - 1e-6 && b.y <= ARENA_HEIGHT - b.radius + 1e-6);
  }

  assert.ok(world.lineageChain.length >= 1);
  const okCheck = await verifyLineageChain(world.lineageChain);
  assert.equal(okCheck.valid, true);
  assert.equal(okCheck.blocksChecked, world.lineageChain.length);

  // Tamper 1 base inside block 0 genome and confirm verification fails closed
  const tampered = structuredClone(world.lineageChain);
  const orig = tampered[0].childGenome;
  tampered[0].childGenome = (orig[0] === "A" ? "T" : "A") + orig.slice(1);
  const badCheck = await verifyLineageChain(tampered);
  assert.equal(badCheck.valid, false);
  assert.equal(badCheck.firstInvalidIndex, 0);
});
