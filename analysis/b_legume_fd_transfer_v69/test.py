import ast
from pathlib import Path
import pandas as pd
from run import gate
from coast import pages
assert pages(0)==[0] and pages(600)==[0,150,300] and max(pages(500000))<=99699
assert gate(pd.DataFrame({'x':range(9)}),['x'])==(False,'sample_size')
assert gate(pd.DataFrame({'x':range(12),'y':range(12)}),['x','y'])==(False,'collinearity')
assert gate(pd.DataFrame({'x':range(10)}),['x'])==(True,'ok')
print('v69 test passed')
