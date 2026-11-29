/* Exhaust signed exterior two-term states by two circular coordinate ranges. */
#ifdef MINIMAL_MINGW_CRT
/* The bundled Lean clang ships its CRT import libraries without MinGW's
   usual C headers. These are the x86_64 LLP64 standard-library ABIs. */
typedef __UINT16_TYPE__ uint16_t;typedef __UINT32_TYPE__ uint32_t;typedef __UINT64_TYPE__ uint64_t;
typedef __SIZE_TYPE__ size_t;typedef long long time_t;typedef void FILE;
extern FILE *fopen(const char*,const char*);extern size_t fread(void*,size_t,size_t,FILE*);
extern int fgetc(FILE*),fclose(FILE*),printf(const char*,...),fflush(FILE*),atoi(const char*);
extern void exit(int),*malloc(size_t),*calloc(size_t,size_t),*realloc(void*,size_t);
extern void qsort(void*,size_t,size_t,int(*)(const void*,const void*));extern time_t _time64(time_t*);
#define time _time64
#define difftime(a,b) ((double)((a)-(b)))
#define NULL ((void*)0)
#define EOF (-1)
#define UINT32_MAX 4294967295U
#else
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#endif

typedef struct { uint32_t label; uint16_t residue; } item;
typedef struct { uint32_t a,b,key,next; } state;
typedef struct { state *ptr; size_t count,capacity; } cell;
static uint32_t n, labels, rows;
static uint16_t **v,*rad;
static item *groups[4]; static uint32_t ng[4];
static cell cells[256];
static uint32_t *heads;
static uint64_t covered, comparisons;

static void require(int ok,const char *msg) {
    if(!ok){printf("FAIL %s\n",msg);exit(2);}
}
static int by_residue(const void *left,const void *right) {
    const item *a=left,*b=right;
    return (int)a->residue-(int)b->residue;
}
static uint32_t lower_bound(const item *a,uint32_t size,uint32_t target) {
    uint32_t lo=0,hi=size;
    while(lo<hi){uint32_t m=lo+(hi-lo)/2;if(a[m].residue<target)lo=m+1;else hi=m;}
    return lo;
}
static uint32_t bucket(int j,uint32_t x,uint32_t y,uint32_t offset) {
    return ((uint16_t)(v[j][x]+v[j][y]+offset))>>11;
}
static void accept(uint32_t x,uint32_t y,uint32_t offset,uint32_t second_quarter) {
    if(y<x || ((x&1) && y==x+1))return;
    uint32_t b1=bucket(1,x,y,offset);
    if((b1>>3)!=second_quarter)return;
    cell *c=&cells[(b1&7)*32+bucket(2,x,y,offset)];
    if(c->count==c->capacity){
        c->capacity=c->capacity?c->capacity+c->capacity/2:1024;
        c->ptr=realloc(c->ptr,c->capacity*sizeof(state));require(c->ptr!=NULL,"cell storage");
    }
    state *s=c->ptr+c->count++;
    s->a=x;s->b=y;
    s->key=(bucket(3,x,y,offset)<<15)|(bucket(4,x,y,offset)<<10)|(bucket(5,x,y,offset)<<5)|bucket(6,x,y,offset);
}
static void visit(uint32_t x,uint32_t g,uint32_t l0,uint32_t u0,uint32_t offset,uint32_t c) {
    uint32_t m=ng[g];const item *p=groups[g];
    uint32_t lo=lower_bound(p,m,l0), hi=lower_bound(p,m,u0+1);
    if(l0<=u0){for(uint32_t k=lo;k<hi;k++)accept(x,p[k].label,offset,c);}
    else{
        for(uint32_t k=lo;k<m;k++)accept(x,p[k].label,offset,c);
        for(uint32_t k=0;k<hi;k++)accept(x,p[k].label,offset,c);
    }
}
static int possible(const state *a,const state *b) {
    /* Coordinate 7 was not used to build this key and usually rejects first. */
    for(uint32_t k=0;k<rows;k++){
        uint32_t j=k+7;if(j>=rows)j-=rows;
        uint32_t dz=(uint16_t)(v[j][a->a]+v[j][a->b]-v[j][b->a]-v[j][b->b]);
        if(dz>rad[j] && dz<65536u-rad[j])return 0;
    }
    return 1;
}
static void flush_cells(void) {
    for(int t=0;t<256;t++){
        cell *c=&cells[t];require(c->count<UINT32_MAX,"cell index width");covered+=c->count;
        for(uint32_t i=0;i<c->count;i++){
            state *s=c->ptr+i;uint32_t prev=heads[s->key];s->next=prev;
            while(prev){
                const state *o=c->ptr+(prev-1);comparisons++;
                if(possible(s,o)){
                    printf("unresolved %u %u %u %u\n",s->a,s->b,o->a,o->b);exit(3);
                }
                prev=o->next;
            }
            heads[s->key]=i+1;
        }
        for(uint32_t i=0;i<c->count;i++)heads[c->ptr[i].key]=0;
        c->count=0;
    }
}
int main(int argc,char **argv) {
    require(argc==4,"native_four INPUT FIRST_SHIFT LAST_SHIFT");
    FILE *f=fopen(argv[1],"rb");require(f!=NULL,"open coordinates");
    uint32_t header[3];require(fread(header,4,3,f)==3 && header[0]==0x16430023,"coordinate header");
    n=header[1];rows=header[2];require(n>0 && n<50000 && rows>=8 && rows<1000,"dimensions");labels=2*n+1;
    rad=malloc(rows*sizeof(uint16_t));require(rad && fread(rad,2,rows,f)==rows,"radii");
    v=malloc(rows*sizeof(*v));require(v!=NULL,"coordinates");
    for(uint32_t j=0;j<rows;j++){
        v[j]=malloc(labels*sizeof(uint16_t));require(v[j] && fread(v[j],2,labels,f)==labels,"coordinate row");
        require(v[j][0]==0,"zero label");
        for(uint32_t k=1;k<labels;k+=2)require((uint16_t)(v[j][k]+v[j][k+1])==0,"sign involution");
        if(j<7)require(rad[j]<255,"eight grid cover with reflected shifts");
    }
    require(fgetc(f)==EOF,"end of coordinates");fclose(f);
    for(uint32_t g=0;g<4;g++)groups[g]=malloc(labels*sizeof(item));
    for(uint32_t k=0;k<labels;k++){
        uint32_t g=v[1][k]>>14;require(groups[g]!=NULL,"angular sort");
        groups[g][ng[g]++]=(item){k,v[0][k]};
    }
    for(int g=0;g<4;g++)qsort(groups[g],ng[g],sizeof(item),by_residue);
    heads=calloc(1u<<20,sizeof(uint32_t));require(heads!=NULL,"bucket heads");
    int first=atoi(argv[2]),last=atoi(argv[3]);require(first>=0 && first<=last && last<=7,"shifts");
    uint64_t expected=1+2ull*n+2ull*n*n;
    for(int delta=first;delta<=last;delta++){
        uint32_t offset=delta*256;covered=0;comparisons=0;time_t begin=time(NULL);
        for(uint32_t b=0;b<32;b++){
            for(uint32_t c=0;c<4;c++){
                for(uint32_t x=0;x<labels;x++){
                    uint32_t l0=(uint16_t)((b<<11)-offset-v[0][x]),u0=(uint16_t)(l0+2047);
                    uint32_t l1=(uint16_t)((c<<14)-offset-v[1][x]),u1=(uint16_t)(l1+16383);
                    uint32_t g=l1>>14,h=u1>>14;
                    visit(x,g,l0,u0,offset,c);if(h!=g)visit(x,h,l0,u0,offset,c);
                }
                flush_cells();
            }
            if(n>20000 && (b+1)%8==0){printf("shift %d first-axis buckets %u/32 states %llu elapsed %.0f\n",delta,b+1,(unsigned long long)covered,difftime(time(NULL),begin));fflush(NULL);}
        }
        require(covered==expected,"complete signed two-term state set");
        printf("partition %d states %llu comparisons %llu elapsed %.0f\n",delta,(unsigned long long)covered,(unsigned long long)comparisons,difftime(time(NULL),begin));fflush(NULL);
    }
    return 0;
}
