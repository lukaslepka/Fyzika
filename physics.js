(function(root){
const angular=p=>['pendulum','double'].includes(p.model);
const dual=p=>['coupled','double'].includes(p.model);
function stiffness(p){switch(p.model){case 'series':return p.k*p.k2/(p.k+p.k2);case 'parallel':case 'between':return p.k+p.k2;default:return p.k}}
function omega(p){return angular(p)?Math.sqrt(p.g/p.l):Math.sqrt(stiffness(p)/p.m)}
function modes(p){let a,c,d;if(p.model==='coupled'){a=(p.k+p.kc)/p.m;d=(p.k2+p.kc)/p.m2;c=p.kc/Math.sqrt(p.m*p.m2)}else if(p.model==='double'){let M=(p.m+p.m2)*p.l*p.l,N=p.m2*p.l2*p.l2,C=p.m2*p.l*p.l2,K=(p.m+p.m2)*p.g*p.l,L=p.m2*p.g*p.l2,det=M*N-C*C,trace=(K*N+L*M)/det,prod=K*L/det;return [Math.sqrt(Math.max(0,(trace-Math.sqrt(Math.max(0,trace*trace-4*prod)))/2)),Math.sqrt(Math.max(0,(trace+Math.sqrt(Math.max(0,trace*trace-4*prod)))/2))]}else return [omega(p)];return [Math.sqrt(Math.max(0,(a+d-Math.hypot(a-d,2*c))/2)),Math.sqrt(Math.max(0,(a+d+Math.hypot(a-d,2*c))/2))]}
function initial(p){let w=omega(p),ph=p.phase*Math.PI/180,ph2=p.phase2*Math.PI/180;return {t:0,x:p.A*Math.cos(ph),v:-p.A*w*Math.sin(ph),x2:dual(p)?p.A2*Math.cos(ph2):0,v2:dual(p)?-p.A2*(p.model==='double'?Math.sqrt(p.g/p.l2):Math.sqrt(p.k2/p.m2))*Math.sin(ph2):0,lost:0,work:0}}
function rates(s,p){let {x,v,x2,v2,t}=s,b=p.real?p.b:0,k=stiffness(p),a,a2=0,F=0,power=0;
if(p.model==='double'){let M=(p.m+p.m2)*p.l*p.l,N=p.m2*p.l2*p.l2,C=p.m2*p.l*p.l2*Math.cos(x-x2),D=p.m2*p.l*p.l2*Math.sin(x-x2),R=-(p.m+p.m2)*p.g*p.l*Math.sin(x)-D*v2*v2-b*v,S=-p.m2*p.g*p.l2*Math.sin(x2)+D*v*v-b*v2,det=M*N-C*C;a=(N*R-C*S)/det;a2=(M*S-C*R)/det;power=b*(v*v+v2*v2)}
else if(p.model==='pendulum'){a=-p.g/p.l*Math.sin(x)-b*v/(p.m*p.l*p.l);power=b*v*v}
else if(p.model==='coupled'){a=(-p.k*x-p.kc*(x-x2)-b*v)/p.m;a2=(-p.k2*x2-p.kc*(x2-x)-b*v2)/p.m2;power=b*(v*v+v2*v2)}
else{F=p.model==='forced'?p.F0*Math.cos(2*Math.PI*p.fb*t):0;a=(-k*x-b*v+F)/p.m;power=b*v*v}
return {x:v,v:a,x2:v2,v2:a2,lost:power,work:F*v}}
function derive(s,p){let {x,v,x2,v2}=s,r=rates(s,p),ke,pe;if(p.model==='double'){ke=.5*(p.m+p.m2)*p.l*p.l*v*v+.5*p.m2*p.l2*p.l2*v2*v2+p.m2*p.l*p.l2*v*v2*Math.cos(x-x2);pe=(p.m+p.m2)*p.g*p.l*(1-Math.cos(x))+p.m2*p.g*p.l2*(1-Math.cos(x2))}
else if(p.model==='pendulum'){ke=.5*p.m*p.l*p.l*v*v;pe=p.m*p.g*p.l*(1-Math.cos(x))}
else if(p.model==='coupled'){ke=.5*p.m*v*v+.5*p.m2*v2*v2;pe=.5*p.k*x*x+.5*p.k2*x2*x2+.5*p.kc*(x-x2)**2}
else{ke=.5*p.m*v*v;pe=.5*stiffness(p)*x*x}
return {...s,pos:x+(angular(p)?0:p.offset),pos2:x2+(angular(p)?0:p.offset),a:r.v,a2:r.v2,ke,pe,e:ke+pe}}
function advance(s,p,dt){let w=omega(p),b=p.real?p.b:0;if(!b&&!angular(p)&&!dual(p)&&p.model!=='forced'){let c=Math.cos(w*dt),sin=Math.sin(w*dt);return {...s,t:s.t+dt,x:s.x*c+s.v*sin/w,v:s.v*c-s.x*w*sin}}
let maxW=Math.max(w,...modes(p),p.model==='forced'?2*Math.PI*p.fb:0),damp=angular(p)?b/Math.min(p.m*p.l*p.l,dual(p)?p.m2*p.l2*p.l2:Infinity):b/Math.min(p.m,dual(p)?p.m2:Infinity),steps=Math.max(1,Math.ceil(dt*Math.max(160,20*maxW,10*damp,angular(p)?10*Math.max(Math.abs(s.v),Math.abs(s.v2)):0))),h=dt/steps,keys=['x','v','x2','v2','lost','work'];function add(q,r,d){let out={...q,t:q.t+d};for(let k of keys)out[k]=q[k]+r[k]*d;return out}for(let i=0;i<steps;i++){let a=rates(s,p),c=rates(add(s,a,h/2),p),d=rates(add(s,c,h/2),p),e=rates(add(s,d,h),p),out={...s,t:s.t+h};for(let k of keys)out[k]=s[k]+h*(a[k]+2*c[k]+2*d[k]+e[k])/6;s=out}return s}
root.Physics={initial,derive,advance,stiffness,omega,modes,angular,dual};if(typeof module!=='undefined')module.exports=root.Physics;
})(typeof globalThis!=='undefined'?globalThis:this);
