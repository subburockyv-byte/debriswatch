from debris import *
s=synthetic(120);a,_=screen(s);b=brute(s)
assert match(b,a)>=.95*len(b) and match(a,b)>=.95*len(a)
e=model_error(s[:20],1);assert e['two-body + J2']['1 h']<e['two-body']['1 h']
print('all checks passed:',len(b),'brute-force events')
