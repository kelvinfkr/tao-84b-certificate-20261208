"""Re-evaluate the new parameter tuples using the earlier independent audit."""
from dataclasses import replace
from fractions import Fraction
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
from audit_numerics import HMR, FS, ctx, point, replay

case = json.loads((HERE / "parameters.json").read_bytes())
ctx.dps = 100
for template in (HMR, FS):
    record = case[template.name]
    d, s, cap, y, ell, q, saving = record["parameters"]
    params = replace(template, discriminant=d, s=s, regulator_cap=cap, y=point(y),
                     log_x=ell, q=q, saving=saving)
    replay(params)
    print("exact upper bound", 2 - Fraction(saving))
    control = Fraction(saving) + Fraction(1, 10**11)
    replay(replace(params, name=template.name + " adjacent negative control",
                   saving=str(control)), reject=True)
