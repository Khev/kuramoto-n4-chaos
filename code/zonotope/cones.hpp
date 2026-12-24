// Extra check of the derivative for points that enter a target.
// Included just below Bundle. The enclosing script supplies a declaration
// before Bundle and a call just after forming J in Bundle::step.
inline void tangent_start(Bundle& z,const V& v){
    V e{0,0,0};
    z.save(v,z.center,e);z.addErrors(e);
}
inline V uniform(double m){return {sym(m),sym(m),sym(m)};}
inline double norm(const V& v){return max({v[0].mag(),v[1].mag(),v[2].mag()});}
// Compute coefficient P+1 of the variational equation, with identity initial data.
M derivative_tail(V tube,double h){
    V q[P+2]; S c[P+1]; series<P+1>(tube,q,c);
    M R; I scaleh=1;
    for(int j=0;j<=P;j++)scaleh=mulpt(scaleh,h);
    for(int col=0;col<3;col++){
        V z{0,0,0}; z[col]=1;
        S a[P+1];
        for(int n=0;n<=P;n++){
            a[n]=diff(z); S ds;
            for(int i=0;i<6;i++){
                I v=0;
                for(int j=0;j<=n;j++)v=v+c[n-j][i]*a[j][i];
                ds[i]=v;
            }
            z=coupling(ds)*inv[n+1];
        }
        R[col]=z*scaleh;
    }
    return R;
}
inline V multiply(const M& A,const G& v){
    return scale(A[0],v[0])+scale(A[1],v[1])+scale(A[2],v[2]);
}
void step_tangents(Bundle *z,const M& J,V tube,double h){
    M R=derivative_tail(tube,h);
    V sums{0,0,0};
    for(int j=0;j<3;j++)for(int i=0;i<3;i++)sums[i]=sums[i]+radius(R[j][i]);
    // ||Df||_inf <= 11*23/80 < 4; on a step sup ||z(t)|| <= 2||z(0)||.
    assert(abs(h)<=0.1);
    for(int j=0;j<2;j++){
        Bundle& T=z[j];
        V err=sums*posmul(I(norm(T.hull())),2);
        T.save(multiply(J,T.center),T.center,err);
        for(int l=0;l<T.size;l++)T.save(multiply(J,T.gen[l]),T.gen[l],err);
        T.addErrors(err);
    }
}
// Interval for each tangent at the first return, BEFORE projecting to the section.
inline V arrive(const Bundle& T,const V& vel,const V& box,I delta){
    V a=T.hull();
    assert(delta.mag()<=0.06);
    I times=I(min(0.,delta.lo()),max(0.,delta.hi()));
    S args=diff(box+vel*times),cs; I tmp;
    for(int i=0;i<6;i++)trig(args[i],tmp,cs[i]);
    auto variation=[&](V w){
        S d=diff(w);
        for(int i=0;i<6;i++)d[i]=d[i]*cs[i];
        return coupling(d);
    };
    V z=uniform(posmul(I(norm(a)),2).hi());
    for(int j=0;j<2;j++)z=a+variation(z)*times;
    return a+variation(z)*delta;
}
// A cross map has inputs (target u,source s), outputs (source u,target s).
// Bound the maximum row sum in the norm max(|u|,|s|/3).
inline bool contraction(const Chart& M,I sign,const V& box,const V& vel,I delta,
                        Bundle* T,double &bound){
    V hit=box+vel*delta; hit[1]=0; // periodicity in g at g=2pi
    V r=scale(field(hit),1.5);
    I A[2][2];
    for(int j=0;j<2;j++){
        V z=arrive(T[j],vel,box,delta);
        I x=z[0]-r[0]*z[1],y=z[2]-r[2]*z[1];
        for(int i=0;i<2;i++)A[i][j]=M.inv[i][0]*x+M.inv[i][1]*y;
    }
    I a=A[0][0],b=A[0][1],c=A[1][0],d=A[1][1];
    if(!(a*sign).good() || (a*sign).lo()<=0)return false;
    I ia=recip(a*sign)*sign;
    I first=radius(ia)+posmul(radius(b*ia),3);
    I second=by(radius(c*ia),3)+radius(d-c*b*ia);
    if(!first.good()||!second.good())return false;
    bound=max(first.hi(),second.hi());
    return bound<0.95;
}
