import numpy as np
import pystet
coord = np.array([[65.0, 0.0]], dtype=np.float32, order="F")
ap = np.full(7, 4.0, dtype=np.float32)
pystet.init(coord, ap, 60.0, 60.0, 43200.0, doincludepotentialin=True, out_dir="manual_pot_zero")
pystet.run(1, isopen=False, out_dir="manual_pot_zero")
print("OK")
