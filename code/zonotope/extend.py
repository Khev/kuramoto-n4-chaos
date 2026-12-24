"""Construct the supplementary C1 checker by instrumenting the independent proof."""
from pathlib import Path
source=Path('certify.cpp').read_text()
def edit(a,b):
    global source
    assert source.count(a)==1,a
    source=source.replace(a,b)
edit('struct Bundle{','struct Bundle;\nvoid step_tangents(Bundle*,const M&,V,double);\nstruct Bundle{')
edit('void step(const V& box,double h){','void step(const V& box,double h,Bundle* T){')
edit('M J=jacobian(box,h);','M J=jacobian(box,h);\n        step_tangents(T,J,tube,h);')
edit('struct Cell{','#include "cones.hpp"\nstruct Cell{')
edit('struct Output{','struct Output{double ratio[2]{0,0};')
edit('B.addErrors(err);','B.addErrors(err);\n    Bundle T[2]; tangent_start(T[0],e); tangent_start(T[1],f);')
edit('B.step(box,h);','B.step(box,h,T);')
edit('out.s[i].mag()>=0.90)return false;', '''out.s[i].mag()>=0.90)return false;
        if(u.lo()<=1 && u.hi()>=-1 &&
            !contraction(M,flip?-1:1,box,vel,(tau-box[1])*recip(speed),T,out.ratio[i]))return false;''')
edit('struct Record{','struct Record{double ratios[2]{0,0};')
edit('I u=(a.src==7','ratios[i]=max(ratios[i],z.ratio[i]);\n            I u=(a.src==7')
edit('strip |s| max %.17g','strip |s| max %.17g  contraction %.17g')
edit('L.sides[j],L.heights[j]);','L.sides[j],L.heights[j],L.ratios[j]);')
Path('extended.cpp').write_text(source)
