"""Standard-library checks. Run using python -B replay.py from any folder."""
from pathlib import Path
import subprocess,sys
if __name__=='__main__':
    for name in ('margins.py','mesh.py','stress.py','nine.py','comparison.py'):
        print('---',name,flush=True)
        subprocess.run([sys.executable,'-B',str(Path(__file__).resolve().with_name(name))],check=True)
    print('R7 finite tests passed')
