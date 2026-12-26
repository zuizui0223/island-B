import numpy as np
from exposure import probabilities
assert np.allclose(probabilities([1,2,2,3],2),[0,.5,.5,1])
assert np.allclose(probabilities([2,2,2],2),[2/3]*3)
print('TIE_TEST pass')
