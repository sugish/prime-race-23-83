/* Enumerate U^3 and (1+U)V in two circular coordinate boxes and self-join. */
typedef unsigned long long u64;
typedef unsigned int u32;
typedef unsigned short u16;
typedef u16 V8 __attribute__((vector_size(16)));

int cross_entry(void *instance,u32 reason,void *reserved) { return 1; }

typedef struct {
    u32 stride,nf,g0,g1,cap,hbits,state_count,reduced_axis_bits;
    const u32 *bits;
    const u16 *coords;
    const V8 *v;
    V8 off;
    const u32 *rad;
    u32 *heads,*next,*keys,*xx,*yy,*zz;
    u64 *seen,compared,unresolved;
} Context;

static inline void add_state(Context *c,u32 x,u32 y,u32 z) {
    V8 sums=c->v[x]+c->v[y]+c->v[z]+c->off;
    u32 key=(sums[1]>>(16-c->bits[1])) & ((1U<<c->reduced_axis_bits)-1);
    for(u32 i=2;i<7;i++) key=(key<<c->bits[i])+(sums[i]>>(16-c->bits[i]));
    u32 at=c->state_count++;
    if(at>=c->cap)return;
    u32 bucket=(key*2654435761U)>>(32-c->hbits);
    u64 mask=1ULL<<(key&63);
    if(c->seen[key>>6]&mask) {
        for(u32 p=c->heads[bucket];p;p=c->next[p-1]) {
            u32 k=p-1;
            if(c->keys[k]!=key)continue;
            c->compared++;
            u32 j=0;
            for(;j<c->nf;j++) {
                const u16 *r=c->coords+j*c->stride;
                u16 d=(u16)(r[x]+r[y]+r[z]-r[c->xx[k]]-r[c->yy[k]]-r[c->zz[k]]);
                if(d>c->rad[j] && ((u16)(-d))>c->rad[j])break;
            }
            if(j==c->nf)c->unresolved++;
        }
    }
    c->seen[key>>6]|=mask;c->next[at]=c->heads[bucket];c->heads[bucket]=at+1;
    c->keys[at]=key;c->xx[at]=x;c->yy[at]=y;c->zz[at]=z;
}

/* A wrapped interval of one box-width intersects the box containing its left
   endpoint and the following box. For a one-box axis visit it only once. */
#ifdef _WIN32
__declspec(dllexport)
#endif
void cross_scan(
    u32 n,u32 stride,u32 nf,u32 j,u32 g,u32 ax0,u32 ax1,u32 cap,u32 hbits,
    const u32 *bits,const u32 *rad,const u16 *coords,const V8 *v,const V8 *offs,
    const u32 *ps,const u16 *px,const u16 *py,const u32 *es,const u32 *ex,
    u32 *heads,u32 *next,u32 *keys,u32 *xx,u32 *yy,u32 *zz,u64 *seen,u64 *stats) {
    Context ctx={stride,nf,j,g,cap,hbits,0,bits[1]-ax1,bits,coords,v,*offs,rad,heads,next,keys,xx,yy,zz,seen,0,0};
    u32 na=1U<<ax0,nb=1U<<ax1;
    for(u32 h=0;h<=2*n;h++) {
        u16 o0=(u16)(v[h][0]+(*offs)[0]),o1=(u16)(v[h][1]+(*offs)[1]);
        u32 first=((u16)((j<<(16-ax0))-o0))>>(16-ax0);
        u32 second=((u16)((g<<(16-ax1))-o1))>>(16-ax1);
        for(u32 a=0;a<(na==1?1:2);a++)for(u32 b=0;b<(nb==1?1:2);b++) {
            u32 ix=(((first+a)&(na-1))<<ax1)+((second+b)&(nb-1));
            for(u32 k=ps[ix];k<ps[ix+1];k++) {
                u32 x=px[k],y=py[k];
                if(h && (!y || x<h || ((h&1) && x==h+1)))continue;
                if(((u16)(v[x][0]+v[y][0]+o0)>>(16-ax0))!=j)continue;
                if(((u16)(v[x][1]+v[y][1]+o1)>>(16-ax1))!=g)continue;
                add_state(&ctx,x,y,h);
            }
            for(u32 k=es[ix];k<es[ix+1];k++) {
                u32 x=ex[k];
                if(((u16)(v[x][0]+o0)>>(16-ax0))!=j)continue;
                if(((u16)(v[x][1]+o1)>>(16-ax1))!=g)continue;
                add_state(&ctx,h,0,x);
            }
        }
    }
    stats[0]=ctx.state_count;stats[1]=ctx.compared;stats[2]=ctx.unresolved;
}
