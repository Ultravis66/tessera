// SPDX-License-Identifier: GPL-3.0-or-later
// The Solver tab test, ending in the run monitor (for the screenshot).
import { run as base } from './solver.js';

export async function run(ctx, app) { await base(ctx, app, true); }
