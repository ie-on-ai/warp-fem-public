"""Does a bare Python float literal mix with float64 in a warp kernel? (two separate modules)"""
import subprocess, sys, tempfile, textwrap, pathlib
CASES = {
    "2.0 * float64": "out[i] = 2.0 * a[i]",
    "identity(dtype=float) * float64": "out[i] = (wp.identity(n=2, dtype=float) * a[i])[0, 0]",
    "wp.float64(2.0) * float64": "out[i] = wp.float64(2.0) * a[i]",
}
for name, body in CASES.items():
    src = textwrap.dedent(f'''
    import warp as wp
    wp.config.quiet = True
    wp.init()
    @wp.kernel
    def k(a: wp.array(dtype=wp.float64), out: wp.array(dtype=wp.float64)):
        i = wp.tid()
        {body}
    a = wp.array([0.25], dtype=wp.float64); o = wp.zeros_like(a)
    try:
        wp.launch(k, dim=1, inputs=[a, o]); print("OK", o.numpy())
    except Exception as e:
        print("FAIL:", [l for l in str(e).splitlines() if l.strip()][-1].strip())
    ''')
    f = pathlib.Path(tempfile.mkdtemp()) / "k.py"; f.write_text(src)
    r = subprocess.run([sys.executable, "-I", str(f)], capture_output=True, text=True)
    print(f"{name}: " + [l for l in r.stdout.splitlines() if l.startswith(("OK", "FAIL"))][-1])
