//! Re-refine archived poles at fixed fit. Default: the five baseline bound states.
//! From code/xb2c: zig build check-pole-stability -Doptimize=ReleaseFast [-- shallow]
const std = @import("std");
const xb = @import("xb");
const driver = @import("driver");
const check = @import("rectangle").check;

const Mode = enum {
    baseline,
    shallow,

    fn sheet(self: Mode) xb.xb_sheet {
        return switch (self) {
            .baseline => .{ .pp = 1, .pv = 1, .vv = 1 },
            .shallow => .{ .pp = -1, .pv = -1, .vv = 1 },
        };
    }
};

const target = 0.0001; // GeV; NOTEBOOK.md, Tolerances.
const residual_bound = 1e-12;

const Trial = struct { root: xb.xb_root, cert: xb.xb_cert };
const Comparison = struct { coarse: Trial, fine: Trial, margin: Trial };

const Workspace = struct {
    ws: *xb.xb_ws,
    plan: []align(16) u8,

    fn init(gpa: std.mem.Allocator, model: *const xb.xb_model) !Workspace {
        var size: usize = 0;
        try check(xb.xb_plan_size(model, &size));
        const plan = try gpa.alignedAlloc(u8, .@"16", size);
        errdefer gpa.free(plan);
        var ws: ?*xb.xb_ws = null;
        try check(xb.xb_ws_create(model, &ws));
        return .{ .ws = ws.?, .plan = plan };
    }

    fn deinit(self: Workspace, gpa: std.mem.Allocator) void {
        xb.xb_ws_destroy(self.ws);
        gpa.free(self.plan);
    }

    fn refine(
        self: Workspace,
        model: *const xb.xb_model,
        bounds: xb.xb_rect,
        sheet: xb.xb_sheet,
        seed: xb.xb_cplx,
        path: xb.xb_path,
    ) !Trial {
        const plan: *xb.xb_plan = @ptrCast(self.plan.ptr);
        var cert: xb.xb_cert = undefined;
        try check(xb.xb_certify(model, bounds, sheet, path, plan, &cert));
        if (cert.failed != 0) {
            std.debug.print("Path {d}: certification failed C{d} over {any}\n", .{ path, cert.failed, bounds });
            return error.UncertifiedPath;
        }
        var root: xb.xb_root = undefined;
        try check(xb.xb_refine(model, self.ws, plan, seed, residual_bound, &root));
        if (root.converged != 1) return error.UnconvergedPole;
        return .{ .root = root, .cert = cert };
    }
};

fn compare(gpa: std.mem.Allocator, base: *const xb.xb_model, doubled: *const xb.xb_model, record: driver.Record, mode: Mode) !Comparison {
    const b = record.bounds;
    const bounds: xb.xb_rect = .{ .re_lo = b[0], .re_hi = b[1], .im_lo = b[2], .im_hi = b[3] };
    const energy = record.pole.?.E;
    const seed: xb.xb_cplx = .{ .re = energy[0], .im = if (mode == .baseline) 0 else energy[1] };
    const sheet = mode.sheet();
    // The broad archived S40 box reaches the PV threshold, where a node-free
    // path cannot keep a positive pole margin. Certify a local box instead.
    const radius = 0.001; // GeV; ten times the pole-shift target.
    const local: xb.xb_rect = .{
        .re_lo = seed.re - radius,
        .re_hi = seed.re + radius,
        .im_lo = seed.im - radius,
        .im_hi = seed.im + radius,
    };
    const margin_bounds = if (mode == .baseline) bounds else local;
    if (margin_bounds.re_lo < bounds.re_lo or margin_bounds.re_hi > bounds.re_hi or
        margin_bounds.im_lo < bounds.im_lo or margin_bounds.im_hi > bounds.im_hi) return error.InvalidArchive;
    const coarse = blk: {
        const work = try Workspace.init(gpa, base);
        defer work.deinit(gpa);
        break :blk try work.refine(base, bounds, sheet, seed, xb.XB_PATH_S40);
    };
    const work = try Workspace.init(gpa, doubled);
    defer work.deinit(gpa);
    const fine = try work.refine(doubled, bounds, sheet, seed, xb.XB_PATH_S40);
    const margin = try work.refine(doubled, margin_bounds, sheet, seed, xb.XB_PATH_MARGIN);
    if (coarse.cert.depth != record.certificate.depth or fine.cert.depth != coarse.cert.depth or margin.cert.depth <= 0 or
        coarse.cert.n_path != record.certificate.n_path or fine.cert.n_path != 2 * coarse.cert.n_path or
        !std.mem.eql(i8, &coarse.cert.node, &record.certificate.node) or !std.mem.eql(i8, &fine.cert.node, &coarse.cert.node) or
        !std.mem.allEqual(i8, &margin.cert.node, 0)) return error.UnexpectedQuadrature;
    return .{ .coarse = coarse, .fine = fine, .margin = margin };
}

fn run(result: *anyerror!Comparison, base: *const xb.xb_model, doubled: *const xb.xb_model, record: driver.Record, mode: Mode) void {
    result.* = compare(std.heap.page_allocator, base, doubled, record, mode);
}

fn distance(a: xb.xb_cplx, b: xb.xb_cplx) f64 {
    return std.math.hypot(a.re - b.re, a.im - b.im);
}

fn less(_: void, a: driver.Record, b: driver.Record) bool {
    return a.pole.?.E[0] < b.pole.?.E[0];
}

pub fn main(init: std.process.Init) !void {
    var args = try std.process.Args.Iterator.initAllocator(init.minimal.args, init.gpa);
    defer args.deinit();
    _ = args.skip();
    const mode = if (args.next()) |arg| std.meta.stringToEnum(Mode, arg) orelse return error.Usage else .baseline;
    if (args.next() != null) return error.Usage;
    const archive = switch (mode) {
        .baseline => "results/baseline-2pp.jsonl",
        .shallow => "results/shallow-2pp.jsonl",
    };
    const wanted: usize = if (mode == .baseline) 5 else 1;
    const sheet_label = if (mode == .baseline) "(+,+,+)" else "(-,-,+)";
    var arena = std.heap.ArenaAllocator.init(init.gpa);
    defer arena.deinit();
    const alloc = arena.allocator();
    const source = try std.Io.Dir.cwd().readFileAlloc(init.io, archive, alloc, .limited(1 << 20));
    var lines = std.mem.tokenizeScalar(u8, source, '\n');
    const header = try std.json.parseFromSliceLeaky(struct { kind: []const u8, params: std.json.Value }, alloc,
        lines.next() orelse return error.InvalidArchive, .{ .ignore_unknown_fields = true });
    if (!std.mem.eql(u8, header.kind, "run") or header.params != .object) return error.InvalidArchive;
    var values = header.params;
    const mu = values.object.getPtr("mu_pv") orelse return error.InvalidArchive;
    if (mu.* != .null) return error.InvalidArchive;
    mu.* = .{ .float = std.math.nan(f64) };
    var params = try std.json.parseFromValueLeaky(xb.xb_params, alloc, values, .{});
    if (params.sector != xb.XB_2PP or params.panel_nodes != 16 or params.panel_length != 0.25)
        return error.InvalidArchive;

    var records: [5]driver.Record = undefined;
    var count: usize = 0;
    while (lines.next()) |line| {
        const tag = try std.json.parseFromSliceLeaky(struct { kind: []const u8, status: std.json.Value = .null }, alloc,
            line, .{ .ignore_unknown_fields = true });
        if (!std.mem.eql(u8, tag.kind, "rectangle")) continue;
        if (tag.status != .string) return error.InvalidArchive;
        if (!std.mem.eql(u8, tag.status.string, "pole")) continue;
        const record = try std.json.parseFromSliceLeaky(driver.Record, alloc, line, .{});
        if (mode == .shallow and !std.mem.eql(u8, record.sheet, sheet_label)) continue;
        if (count == wanted or record.pole == null or record.path != .s40 or
            !std.mem.eql(u8, record.sheet, sheet_label) or record.certificate.failed != 0 or
            (mode == .baseline and record.certificate.depth != 0)) return error.InvalidArchive;
        records[count] = record;
        count += 1;
    }
    if (count != wanted) return error.InvalidArchive;
    std.mem.sort(driver.Record, records[0..count], {}, less);

    var base: ?*xb.xb_model = null;
    try check(xb.xb_model_create(&params, &base));
    defer xb.xb_model_destroy(base);
    params.panel_nodes *= 2;
    var doubled: ?*xb.xb_model = null;
    try check(xb.xb_model_create(&params, &doubled));
    defer xb.xb_model_destroy(doubled);

    var results: [records.len]anyerror!Comparison = undefined;
    var group: std.Io.Group = .init;
    defer group.cancel(init.io);
    for (records[0..count], results[0..count]) |record, *result|
        try group.concurrent(init.io, run, .{ result, base.?, doubled.?, record, mode });
    try group.await(init.io);

    var buf: [4096]u8 = undefined;
    var stdout = std.Io.File.stdout().writer(init.io, &buf);
    const out = &stdout.interface;
    var passed = true;
    for (records[0..count], results[0..count]) |record, result| {
        const value = result catch |err| {
            passed = false;
            try out.print("FAIL {s} {s}\n", .{ record.id, @errorName(err) });
            continue;
        };
        const a = value.coarse.root;
        const b = value.fine.root;
        const c = value.margin.root;
        const archived = record.pole.?.E;
        const replay = distance(a.energy, .{ .re = archived[0], .im = archived[1] });
        const nodes = distance(b.energy, a.energy);
        const path = distance(c.energy, b.energy);
        const ok = replay <= target and nodes <= target and path <= target;
        passed = passed and ok;
        try out.print("{s} {s} E16=({e},{e}) E32=({e},{e}) Emargin=({e},{e}) GeV " ++
            "replay={e} nodes={e} path={e} MeV residuals=({e},{e},{e}) " ++
            "n_path=({d},{d},{d}) H_margin={d} MeV\n", .{
            if (ok) "PASS" else "FAIL", record.id,
            a.energy.re, a.energy.im, b.energy.re, b.energy.im, c.energy.re, c.energy.im,
            1000 * replay, 1000 * nodes, 1000 * path, a.residual, b.residual, c.residual,
            value.coarse.cert.n_path, value.fine.cert.n_path, value.margin.cert.n_path,
            1000 * value.margin.cert.depth,
        });
    }
    try out.flush();
    if (!passed) return error.PoleStability;
}
