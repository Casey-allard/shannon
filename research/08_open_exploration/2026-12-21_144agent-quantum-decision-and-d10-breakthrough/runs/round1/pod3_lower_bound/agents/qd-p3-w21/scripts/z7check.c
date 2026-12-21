/* Exact independent-set checker for Z7^d points (uint8 little-endian coords).
 * Bucket by first k coordinates, enumerate all 3^k neighbor prefix keys,
 * verify all remaining coordinates are within cyclic distance 1.
 * Exit 0 and print JSON stats iff independent and duplicate-free.
 * Build: cc -O3 -o /tmp/z7check z7check.c */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static int D, K;
static int M;
static unsigned char *P;
static uint64_t *keys;
static int *head, *nxt;      /* hash: prefix key -> linked list of point indices */
static uint64_t HMASK;

static inline uint64_t hash64(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33; return x;
}
static inline int prefix_key(const unsigned char *p) {
    uint64_t k=0; for (int j=K-1;j>=0;j--) k=k*7+p[j];
    return (int)k;
}
static int lookup(int key) {
    uint64_t h=hash64((uint64_t)key)&HMASK;
    while (head[h]!=-1 && keys[h]!=(uint64_t)key) h=(h+1)&HMASK;
    return (int)h;
}
static int insert(int key, int idx) {
    uint64_t h=hash64((uint64_t)key)&HMASK;
    while (head[h]!=-1 && keys[h]!=(uint64_t)key) h=(h+1)&HMASK;
    if (head[h]==-1) { keys[h]=(uint64_t)key; }
    nxt[idx]=head[h]; head[h]=idx;
    return 0;
}

int main(int argc,char**argv){
    if(argc<4){fprintf(stderr,"usage: %s file.bin d k\n",argv[0]);return 2;}
    const char *fn=argv[1]; D=atoi(argv[2]); K=atoi(argv[3]);
    if(D<1||D>16||K<0||K>D) return 2;
    FILE *f=fopen(fn,"rb"); if(!f){perror("open");return 2;}
    fseek(f,0,SEEK_END); long sz=ftell(f); fseek(f,0,SEEK_SET);
    if(sz % D){fprintf(stderr,"size not divisible by d\n");return 2;}
    M=(int)(sz/D);
    P=malloc((size_t)sz); if(!P){return 2;}
    if(fread(P,1,sz,f)!=(size_t)sz){fprintf(stderr,"read fail\n");return 2;}
    fclose(f);
    size_t hsize=1024; while(hsize < (size_t)M*2+16) hsize<<=1;
    HMASK=hsize-1;
    keys=malloc(hsize*sizeof(uint64_t)); head=malloc(hsize*sizeof(int));
    nxt=malloc((size_t)M*sizeof(int));
    if(!keys||!head||!nxt){fprintf(stderr,"alloc fail\n");return 2;}
    for(size_t i=0;i<hsize;i++) head[i]=-1;
    /* insert all points by prefix; duplicates detected by checking exact key later */
    for(int i=0;i<M;i++) insert(prefix_key(P+(size_t)i*D), i);
    /* check duplicate points via hash of full coordinates? do in pair loop: same point conflicts
       (all coords equal) so will be detected as conflict; but report separately maybe skip. */
    int64_t cand=0, checks=0;
    /* Precompute per-coordinate digit weights (base7 little-endian) */
    int pow7[17]; pow7[0]=1; for(int j=1;j<=16;j++) pow7[j]=pow7[j-1]*7;
    /* split prefix coords into two halves for fast neighbor key enumeration */
    int k1=K/2, k2=K-k1;
    int L1=1; for(int j=0;j<k1;j++) L1*=3;
    int L2=1; for(int j=0;j<k2;j++) L2*=3;
    int *offs1=malloc(L1*sizeof(int)); int *offs2=malloc(L2*sizeof(int));
    /* each offset index in [0,3^k) is base-3 digits; store key contribution by digit value */
    for(int t=0;t<L1;t++) offs1[t]=t;
    for(int t=0;t<L2;t++) offs2[t]=t;
    int *lk=malloc((size_t)L1*sizeof(int));
    int *rk=malloc((size_t)L2*sizeof(int));
    for(int i=0;i<M;i++){
        const unsigned char *p=P+(size_t)i*D;
        /* build left neighbor prefix keys */
        lk[0]=0; int len=1;
        for(int j=0;j<k1;j++){
            int v=p[j]; int w=pow7[j];
            int contrib[3]={((v+6)%7)*w, v*w, ((v+1)%7)*w};
            for(int t=0;t<len;t++){int base=lk[t];}
            /* expand */
            for(int t=len-1;t>=0;t--){
                int base=lk[t];
                lk[t*3+0]=base+contrib[0];
                lk[t*3+1]=base+contrib[1];
                lk[t*3+2]=base+contrib[2];
            }
            len*=3;
        }
        rk[0]=0; len=1;
        for(int j=k1;j<K;j++){
            int v=p[j]; int w=pow7[j];
            int contrib[3]={((v+6)%7)*w, v*w, ((v+1)%7)*w};
            for(int t=len-1;t>=0;t--){
                int base=rk[t];
                rk[t*3+0]=base+contrib[0];
                rk[t*3+1]=base+contrib[1];
                rk[t*3+2]=base+contrib[2];
            }
            len*=3;
        }
        for(int a=0;a<L1;a++){
            int base=lk[a];
            for(int b=0;b<L2;b++){
                int key=base+rk[b];
                uint64_t h=hash64((uint64_t)key)&HMASK;
                while(head[h]!=-1 && keys[h]!=(uint64_t)key) h=(h+1)&HMASK;
                if(head[h]==-1) continue;
                for(int j=head[h];j!=-1;j=nxt[j]){
                    if(j==i) continue;
                    cand++;
                    const unsigned char *q=P+(size_t)j*D;
                    int ok=1;
                    for(int c=K;c<D;c++){
                        int diff=p[c]-q[c]; if(diff<0) diff=-diff;
                        if(!(diff<=1 || diff==6)){ok=0;break;}
                    }
                    checks+=D-K;
                    if(ok){
                        printf("{\"independent\":false,\"conflict\":[%d,%d],\"cand\":%lld}\n",i,j,(long long)cand);
                        return 1;
                    }
                }
            }
        }
        if((i+1)% (M/10+1)==0) fprintf(stderr,"progress %d/%d cand=%lld\n",i+1,M,(long long)cand);
    }
    printf("{\"independent\":true,\"M\":%d,\"d\":%d,\"prefix_k\":%d,\"candidates_tested\":%lld}\n",M,D,K,(long long)cand);
    return 0;
}
