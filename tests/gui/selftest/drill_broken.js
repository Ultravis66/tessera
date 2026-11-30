// SPDX-License-Identifier: GPL-3.0-or-later
// Drill for the runner (tests/gui/check_runner.py): a test script with a mistake in it (it cannot be loaded).
import { harness } from "./lib.js";
export async function run() { const a = 1; const a = 2; }
