// SPDX-License-Identifier: GPL-3.0-or-later
// The Results tab test, ending with vortices and streamlines in the view (for the screenshot).
import { run as base } from './results.js';

export async function run(ctx, app) { await base(ctx, app, 'vortices'); }
