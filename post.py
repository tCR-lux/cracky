import sys, runpy, traceback

force, neck, med, out = sys.argv[1:5]
steps = [
    ("gauss_check.py", [med, out]),
    ("post_curves.py", [force, neck, out]),
    ("post_profiles.py", [med, out]),
    ("post_anim.py", [med, out]),
]

failed = []
for script, args in steps:
    print(f"== {script}")
    sys.argv = [script, *args]
    try:
        runpy.run_path(script, run_name="__main__")
    except SystemExit as e:
        if e.code not in (None, 0):
            failed.append(script); print(f"{script} exited: {e.code}")
    except Exception:
        traceback.print_exc(); failed.append(script)

if failed:
    sys.exit(f"failed: {', '.join(failed)}")
