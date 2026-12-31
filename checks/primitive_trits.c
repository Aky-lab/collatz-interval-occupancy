/* Integer certificate for primitive ternary fourth moments.
   Requires 64-bit size_t and unsigned __int128. No external libraries. */
#include <stddef.h>
extern int printf(const char *, ...);
extern void *calloc(size_t, size_t);
extern void free(void *);
extern void exit(int);

typedef unsigned long long U;
typedef unsigned __int128 Wide;
static U mod, neginv, one;
static const U primes[] = {
    4611685861111045789ULL, 4611685819269632977ULL,
    4611685798348926571ULL, 4611685331119816837ULL
};

static void check(int ok) { if (!ok) exit(3); }

static U *allocate(size_t n) {
    U *v = calloc(n, sizeof(U));
    check(v != NULL);
    return v;
}

static U mul(U a, U b) {
    Wide t = (Wide)a*b;
    U k = (U)t*neginv;
    U r = (U)((t+(Wide)k*mod) >> 64);
    return r >= mod ? r-mod : r;
}
static U add(U a, U b) { return a+b >= mod ? a+b-mod : a+b; }
static U power(U x, U n) {
    U r = one;
    while (n) {
        if (n&1) r = mul(r,x);
        x=mul(x,x); n>>=1;
    }
    return r;
}

static void setup(U p) {
    mod = p;
    check(p < (1ULL<<62));
    neginv = 1;
    for (int i=0; i<6; i++) neginv *= 2-p*neginv;
    neginv = -neginv;
    one = ((Wide)1<<64)%p;
    check(mul(one,one)==one && (U)(p*neginv)==(U)-1);
}

static U primitive(const U *v, size_t n, U p) {
    setup(p);
    U *a=allocate(n);
    U square = ((Wide)one*one)%p;
    /* Input with base-3 digit reversal. */
    size_t r=0;
    for (size_t i=0; i<n; i++) {
        a[r]=mul(v[i],square);
        if (i+1<n) {
            size_t k=n/3;
            while (r>=2*k) { r-=2*k; k/=3; }
            r+=k;
        }
    }
    U two=add(one,one), c=power(two,(p-1)/3), cc=mul(c,c);
    check(c!=one && mul(c,cc)==one && (p-1)%n==0);
    for (size_t m=1; m<n; m*=3) {
        U root=power(two,(p-1)/(3*m));
        U *w=allocate(m);
        w[0]=one;
        for (size_t j=1; j<m; j++) w[j]=mul(w[j-1],root);
        check(mul(w[m-1],root)==c);
        for (size_t i=0; i<n; i+=3*m) {
            for (size_t j=0; j<m; j++) {
                U x=a[i+j], y=mul(a[i+j+m],w[j]);
                U z=mul(a[i+j+2*m],mul(w[j],w[j]));
                a[i+j]    =add(x,add(y,z));
                a[i+j+m]  =add(x,add(mul(c,y),mul(cc,z)));
                a[i+j+2*m]=add(x,add(mul(cc,y),mul(c,z)));
            }
        }
        free(w);
    }
    U result=0;
    for (size_t j=1; j<n; j+=3) {
        U value=mul(a[j],a[n-j]);
        result=add(result,mul(value,value));
    }
    free(a);
    return mul(add(result,result),1);  /* remove Montgomery factor */
}

static void run(int depth, U num, U den, int scale) {
    check(depth>=1 && depth<=16 && num>=1 && num<den && den<=1024 &&
          scale>=1 && scale<=50);
    size_t n=1;
    U *v=allocate(1);
    v[0]=1ULL<<scale;
    for (int d=1; d<=depth; d++) {
        n*=3;
        U *next=allocate(n);
        /* v_d(y)=p*[2y=1 mod 3]*v_{d-1}((2y-1)/3)+(1-p)*v_d(2y).
           Start at zero, burn in 80 steps, then visit all units. */
        size_t y=1;
        for (int i=0; i<80; i++) y=(2*y)%n;
        U last=0;
        for (size_t i=0; i<80+2*n/3; i++) {
            U prev=(y%3==1 ? v[(y-1)/3] : 0);
            last=(num*prev+(den-num)*last)/den;
            y=(y&1 ? y+n : y)/2;
            if (i>=80) next[y]=last;
        }
        check(y==1);
        free(v); v=next;
    }
    U mass=0;
    for (size_t i=0; i<n; i++) mass+=v[i];
    check(mass<=(1ULL<<scale));
    printf("T %d %llu %llu %d %llu",depth,num,den,scale,mass);
    for (int i=0; i<4; i++) printf(" %llu",primitive(v,n,primes[i]));
    printf("\n");
    free(v);
}

int main(void) {
    run(3,5,8,48);
    run(6,5,8,48);
    run(15,5,8,48);
    return 0;
}
