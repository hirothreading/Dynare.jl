import re,sys
src=open(sys.argv[1],encoding='utf8').read()
code='\n'.join(l for l in src.split('\n') if not l.strip().startswith('!'))
code=re.sub(r'&\s*\n\s*&?','',code)
cols={}; poly=[None]*1111
for m in re.finditer(r'\b(v|poly)\((\d+):(\d+)(?:,(\d+))?\)\s*=\s*\(/(.*?)/\)',code,re.S):
    name,a,b,c,body=m.groups(); a,b=int(a),int(b)
    x=[int(t) for t in body.replace('\n',' ').split(',')]
    assert len(x)==b-a+1,(name,a,b,c,len(x))
    if name=='poly': poly[a-1:b]=x
    else:
        d=cols.setdefault(int(c),{})
        for i,t in zip(range(a,b+1),x): assert i not in d; d[i]=t
assert None not in poly and len(poly)==1111
out=[]
def emit(name,x,indent=4,width=150):
    s=' '*indent; lines=[]
    for t in x:
        t=f'{t}, '
        if len(s)+len(t.rstrip())>width: lines.append(s.rstrip()); s=' '*indent
        s+=t
    lines.append(s.rstrip()); return '\n'.join(lines)
print('''# The numbers of the Sobol sequence of MATLAB Dynare 7.2 (S. Joe and F. Y. Kuo, "Remark on Algorithm 659: Implementing Sobol's Quasirandom Sequence
# Generator", ACM Transactions on Mathematical Software 29(1), 2003, 49-57), for up to 1111 dimensions: extracted by test/parity/gsa_sobol/make_tables.py
# from mex/sources/sobol/sobol.f08 of Dynare 7.2 (https://git.dynare.org/Dynare/dynare). Don't edit by hand.
#
# Copyright (C) 2004-2009 John Burkardt
# Copyright (C) 2023-2026 Dynare Team
# That file is distributed under the GNU Lesser General Public License, version 3 or later: <https://www.gnu.org/licenses/>.

# the primitive polynomials: the bits of element i are the coefficients of the polynomial of dimension i (the first dimension doesn't use its own)''')
print('const SOBOL_POLYNOMIALS = Int64[\n'+emit('p',poly)+'\n]\n')
print('# the initial direction numbers: element j holds those of column j, from dimension 1112 - length to dimension 1111')
print('const SOBOL_INITIAL = [')
for c in sorted(cols):
    if c==1: continue
    d=cols[c]; lo=min(d); assert sorted(d)==list(range(lo,1112)),c
    # every dimension whose polynomial has at least c terms must be there
    for i in range(2,1112):
        if poly[i-1].bit_length()-1>=c: assert i>=lo,(i,c)
        else: assert i<lo,(i,c)
    print('    Int64['); print(emit('v',[d[i] for i in range(lo,1112)],8)); print('    ],')
print(']')
