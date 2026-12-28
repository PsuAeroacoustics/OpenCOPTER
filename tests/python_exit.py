"""Python must exit cleanly after using the opencopter module.

Runs short scripts in interpreters of their own and checks how each one ends.
Calling a function of the module with the wrong number of arguments used to
crash the process at exit, even if the script had caught the error.

Usage: python3 tests/python_exit.py    (with libopencopter built in the root)
"""
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# pyd passes this error through D as a PythonException, which holds Python
# objects. Errors from constructors take another path and never crashed.
CAUGHT = """
try:
	oc.step()
except TypeError:
	pass
else:
	raise SystemExit("expected an error")
"""

# name, script, expected exit code
CASES = [
	("import only", "", 0),
	("caught error", CAUGHT, 0),
	("many caught errors", "for i in range(1000):\n" + CAUGHT.replace("\n", "\n\t"), 0),
	("uncaught error", "oc.step()", 1),
	("exit code kept after an error", CAUGHT + "import sys; sys.exit(3)", 3),
	("objects alive at exit", "v = oc.Vec3([1, 2, 3])" + CAUGHT, 0),
]


def main():
	env = dict(os.environ, PYTHONPATH=ROOT)
	failures = 0
	for name, script, expected in CASES:
		result = subprocess.run([sys.executable, "-c", "import libopencopter as oc\n" + script],
			env=env, capture_output=True, text=True, timeout=120)
		ok = result.returncode == expected
		failures += not ok
		print(f"{'ok  ' if ok else 'FAIL'} {name}: exit code {result.returncode}, expected {expected}")
		if not ok:
			print(result.stderr[-2000:])
	return 1 if failures else 0


if __name__ == "__main__":
	sys.exit(main())
