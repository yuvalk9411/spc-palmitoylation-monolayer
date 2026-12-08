#!/bin/bash
# Hysteresis plots: expansion labels below their points; add --replot (redraw from CSVs only).
cd ~/gromacs_projects/monolayer_benchmark/analysis/hysteresis || exit 1
cp hysteresis.py hysteresis_v2_20261121.py
python3 - << 'PY'
p = "hysteresis.py"
s = open(p).read()
old = 'textcoords="offset points", xytext=(7, 4), fontsize=7, color="#333333")'
new = ('textcoords="offset points", xytext=((7, 4) if s in ("s1", "s2", "s3", "s4") else (7, -11)), '
       'fontsize=7, color="#333333")')
assert old in s, "label line not found"
s = s.replace(old, new, 1)
guard = '    check() if "--check" in sys.argv else main()'
assert guard in s, "main guard not found"
replot = ('def replot():\n'
          '    ps = pd.read_csv(os.path.join(OUT, "hysteresis_per_stage.csv"))\n'
          '    plot(ps, "APL_nm2", "Area per lipid (nm²)", "hysteresis_apl")\n'
          '    plot(ps, "S_DPPC", "DPPC tail order S", "hysteresis_order")\n'
          '    print("Replotted hysteresis_apl and hysteresis_order from hysteresis_per_stage.csv")\n\n\n')
s = s.replace('if __name__ == "__main__":', replot + 'if __name__ == "__main__":', 1)
s = s.replace(guard, '    if "--check" in sys.argv:\n        check()\n    elif "--replot" in sys.argv:\n'
                     '        replot()\n    else:\n        main()', 1)
open(p, "w").write(s)
print("patched")
PY
python3 hysteresis.py --replot
