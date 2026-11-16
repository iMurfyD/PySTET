import pystet
import numpy as np, math

L = 4.0
lat = math.acos(math.sqrt(1.0/L)) * (180.0/math.pi)
coord_id = np.array([[lat, 0.0]], dtype=np.float32, order='F')
ap_i = np.full(7, 4.0, dtype=np.float32)

print('Initializing STET...')
pystet.init(coord_id, ap_i, 60.0, 60.0, 43200.0, nameplanet='EARTH', doincludepotentialin=False, out_dir='output')
print('Running STET...')
pystet.run(1, False, False, out_dir='output')
print('Success!')