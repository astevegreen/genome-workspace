// Shared helpers for the handoff tool tests (tools/*.test.mjs, tools/hooks/*.test.mjs).
import { spawnSync } from "node:child_process";
import { mkdtempSync, mkdirSync, realpathSync, rmSync, writeFileSync } from "node:fs";
import os from "node:os";
import path from "node:path";
import { after } from "node:test";

export const HOOKS = import.meta.dirname;

// Every folder tempDir makes is removed when the test file's tests end (each file is its own process).
const made = [];
after(() => {
  for (const dir of made) {
    try {
      rmSync(dir, { recursive: true, force: true, maxRetries: 2 });
    } catch {
      // Windows may still hold a file open: a folder left behind never fails a test.
    }
  }
});

// A new temp folder named `prefix` plus random characters.
export function tempDir(prefix) {
  const dir = mkdtempSync(path.join(os.tmpdir(), prefix));
  made.push(dir);
  return dir;
}

// Run a hook script with `input` as its stdin JSON, the way Claude Code does.
export function runHook(script, input, { args = [], env = {} } = {}) {
  const r = spawnSync(process.execPath, [path.join(HOOKS, script), ...args], {
    input: JSON.stringify(input),
    encoding: "utf8",
    env: { ...process.env, ...env },
    windowsHide: true,
  });
  let json = null;
  try { json = r.stdout.trim() ? JSON.parse(r.stdout) : null; } catch {}
  return { status: r.status, stdout: r.stdout, stderr: r.stderr, json };
}

export function sh(cmd, args, cwd) {
  const r = spawnSync(cmd, args, { cwd, encoding: "utf8", windowsHide: true });
  if (r.status !== 0) throw new Error(`${cmd} ${args.join(" ")}: ${r.stderr}`);
  return r.stdout.trim();
}

// A throwaway git repository on branch main with one commit.
export function tempRepo(files = {}) {
  const dir = realpathSync(mkdtempSync(path.join(os.tmpdir(), "genome-hook-test-")));
  sh("git", ["init", "-q", "-b", "main"], dir);
  sh("git", ["config", "user.email", "test@example.com"], dir);
  sh("git", ["config", "user.name", "Test"], dir);
  sh("git", ["config", "commit.gpgsign", "false"], dir);
  writeFiles(dir, { "README.md": "test\n", ...files });
  sh("git", ["add", "-A"], dir);
  sh("git", ["commit", "-q", "-m", "init"], dir);
  return dir;
}

export function writeFiles(dir, files) {
  for (const [rel, content] of Object.entries(files)) {
    const abs = path.join(dir, rel);
    mkdirSync(path.dirname(abs), { recursive: true });
    writeFileSync(abs, content);
  }
}
