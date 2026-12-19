"""Recompute the leave-Hawaii-out check from regional totals, in island-summed points."""
from bounds import I,T,U
n=106
haw_total,haw_intro,haw_outside=461.91295,256.198889,160.192758
without=T*n-haw_total
known=I*n-haw_intro
print(f'Hawaii share of tagged introduced contribution {haw_intro/(I*n):.2%}')
print(f'Tagged introduced share outside Hawaii {known/without:.2%}')
print(f'Majority threshold outside Hawaii {(without/2-known)/(U*n-haw_outside):.2%}')
assert .079<known/without<.081
