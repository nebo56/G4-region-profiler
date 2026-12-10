# Re-implementation of rG4detector detection mode (OrensteinLab/rG4detector code/utils.py), ensemble of 11 models
import sys, numpy as np
from tensorflow.keras.models import load_model
mdir, fa, out = sys.argv[1:4]
seq = ''.join(l.strip() for l in open(fa) if not l.startswith('>')).upper()
models = [load_model(f'{mdir}/model_{i}.h5', compile=False) for i in range(11)]
W = models[0].input_shape[1]
enc = {'A':[1,0,0,0],'C':[0,1,0,0],'G':[0,0,1,0],'T':[0,0,0,1],'N':[.25]*4,'Z':[0]*4}
s = 'Z'*(W-1) + seq + 'Z'*(W-1)
oh = np.array([enc[c] for c in s], dtype='float32')
sub = np.lib.stride_tricks.sliding_window_view(oh, (W,4)).reshape(-1, W, 4)
pred = np.zeros(len(sub))
for m in models:
    for i in range(0, len(sub), 5000): pred[i:i+5000] += m(sub[i:i+5000]).numpy().ravel()/len(models)
g = np.zeros(W); c = 0
for x in range(-W//2, W//2+1):
    if x == 0: continue
    g[c] = np.exp(-((x-11)**2)/(2*8**2)); c += 1
g /= g.sum()
pos = np.convolve(pred, g, 'valid')
assert len(pos) == len(seq), (len(pos), len(seq))
np.savetxt(out, pos, fmt='%.4f'); print('W', W, 'len', len(pos), 'max', pos.max())
