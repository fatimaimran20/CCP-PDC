// SmogCast - Phase 1 verified SERIAL baseline (C++17, standard library only)
// Update: C' = C + dt*[K*lap(C)/dx^2 - A - lambda*C + S], A = first-order upwind advection.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
using std::string; using std::vector;
using Clock = std::chrono::steady_clock;
static double since(Clock::time_point t){ return std::chrono::duration<double>(Clock::now()-t).count(); }
static void die(const string& m){ std::fprintf(stderr,"ERROR: %s\n",m.c_str()); std::exit(1); }

struct Config {
    double domain_m = 120000.0;   // 120 km x 120 km
    double K = 50.0;              // m^2/s (given)
    double lambda = 1.0e-5;       // 1/s (assumption A2)
    double bc_bg = 35.0;          // W,S,N boundary ug/m3 (assumption A3)
    double bc_east = 150.0;       // E boundary, crop-burning band (assumption A3)
    double umax = 3.0, vmax = 3.0;// stability bounds (given)
    int hours = 48;
};

// Grid is (n+2) x (n+2): one layer of ghost cells. i = row (y), j = column (x).
static inline size_t at(int i,int j,int n){ return (size_t)i*(n+2)+j; }

static void set_ghosts(vector<double>& c,int n,double west,double east,double south,double north){
    for(int k=1;k<=n;k++){
        c[at(k,0,n)]=west;    c[at(k,n+1,n)]=east;
        c[at(0,k,n)]=south;   c[at(n+1,k,n)]=north;
    }
}

// One time step: read cur, write nxt. u,v in m/s and src in ug/m3/s are n*n arrays.
static void step(const vector<double>& cur, vector<double>& nxt, int n,
                 const double* u, const double* v, const double* src,
                 double dt, double dx, double K, double lambda){
    const double kd = K/(dx*dx), idx = 1.0/dx;
    for(int i=1;i<=n;i++){
        for(int j=1;j<=n;j++){
            const size_t p = at(i,j,n), q = (size_t)(i-1)*n+(j-1);
            const double c=cur[p], w=cur[p-1], e=cur[p+1], s=cur[p-(n+2)], no=cur[p+(n+2)];
            const double diff = kd*(e+w+s+no-4.0*c);
            const double adv  = (u[q]>0 ? u[q]*(c-w) : u[q]*(e-c))*idx
                              + (v[q]>0 ? v[q]*(c-s) : v[q]*(no-c))*idx;
            nxt[p] = c + dt*(diff - adv - lambda*c + src[q]);
        }
    }
}

static int steps_per_hour(const Config& cf,double dx){
    double dtmax = 0.9/((cf.umax+cf.vmax)/dx + 4.0*cf.K/(dx*dx));
    return (int)std::ceil(3600.0/dtmax);
}

// 3x3 = 9 districts (assumption A4); synthetic population peaked at the centre (A5)
static inline int district(int i,int j,int n){ return (i*3/n)*3 + (j*3/n); }
static inline double population(int i,int j,int n){
    double y=(i+0.5)/n-0.5, x=(j+0.5)/n-0.5;
    return 1.0 + 20.0*std::exp(-(x*x+y*y)/0.02);
}

static void reduce_hour(const vector<double>& c,int n,int hour,const vector<double>& pop,
                        vector<int>& order, FILE* stats, FILE* hot){
    double sum[9]={0}, mx[9], ps[9]={0}, pc[9]={0}; int cnt[9]={0};
    long over150=0, over250=0;
    for(int d=0;d<9;d++) mx[d]=-1e300;
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){
        double val=c[at(i+1,j+1,n)]; int d=district(i,j,n); size_t q=(size_t)i*n+j;
        sum[d]+=val; cnt[d]++; mx[d]=std::max(mx[d],val);
        ps[d]+=val*pop[q]; pc[d]+=pop[q];
        if(val>150.0) over150++;
        if(val>250.0) over250++;
    }
    for(int q=0;q<n*n;q++) order[q]=q;
    const int top=std::min(20,n*n);
    auto value=[&](int q){ return c[at(q/n+1,q%n+1,n)]; };
    std::partial_sort(order.begin(),order.begin()+top,order.end(),[&](int a,int b){
        double x=value(a), y=value(b); return x!=y ? x>y : a<b; }); // deterministic ties
    if(!stats) return;
    for(int d=0;d<9;d++)
        std::fprintf(stats,"%d,%d,%.10f,%.10f,%.10f,%ld,%ld\n",hour,d,sum[d]/cnt[d],mx[d],ps[d]/pc[d],over150,over250);
    for(int r=0;r<top;r++)
        std::fprintf(hot,"%d,%d,%d,%d,%.10f\n",hour,r+1,order[r]/n,order[r]%n,value(order[r]));
}

static FILE* open_or_die(const string& p,const char* mode){
    FILE* f=std::fopen(p.c_str(),mode); if(!f) die("cannot open "+p); return f;
}

// Reads exactly k comma-separated numbers from a line
static void parse(const char* line,double* out,int k){
    const char* p=line;
    for(int a=0;a<k;a++){
        char* end; out[a]=std::strtod(p,&end);
        if(end==p) die(string("bad CSV line: ")+line);
        p=(*end==',')?end+1:end;
    }
}

static int self_test(){
    int fails=0; const int n=21; const double dx=1000, dt=100, K=50, lam=1e-5;
    auto check=[&](const char* name,bool ok){ std::printf("[%s] %s\n",ok?"PASS":"FAIL",name); if(!ok) fails++; };
    vector<double> a((n+2)*(n+2)), b(a), z(n*n,0.0), s(n*n,0.01), u(n*n,2.0);
    // 1 and 2: uniform field (ghosts follow the field) has an exact discrete solution
    for(int with_src=0;with_src<2;with_src++){
        std::fill(a.begin(),a.end(),100.0); double exact=100.0;
        for(int t=0;t<200;t++){
            set_ghosts(a,n,exact,exact,exact,exact);
            step(a,b,n,z.data(),z.data(),with_src?s.data():z.data(),dt,dx,K,lam);
            a.swap(b); exact = exact + dt*(-lam*exact + (with_src?0.01:0.0));
        }
        check(with_src?"uniform decay + source matches exact recurrence":"uniform decay matches exact recurrence",
              std::fabs(a[at(11,11,n)]-exact)<1e-9);
    }
    // 3: pure diffusion of a centred pulse stays symmetric and conserves mass before reaching edges
    std::fill(a.begin(),a.end(),0.0); a[at(11,11,n)]=1000; b=a;
    for(int t=0;t<8;t++){ set_ghosts(a,n,0,0,0,0); step(a,b,n,z.data(),z.data(),z.data(),dt,dx,K,0.0); a.swap(b); }
    double mass=0; for(int i=1;i<=n;i++) for(int j=1;j<=n;j++) mass+=a[at(i,j,n)];
    check("diffusion conserves mass",std::fabs(mass-1000)<1e-9);
    check("diffusion is 4-way symmetric",std::fabs(a[at(11,9,n)]-a[at(11,13,n)])<1e-12 &&
          std::fabs(a[at(9,11,n)]-a[at(13,11,n)])<1e-12 && std::fabs(a[at(11,9,n)]-a[at(9,11,n)])<1e-12);
    // 4: upwind direction: with u>0 a pulse moves towards +x only
    std::fill(a.begin(),a.end(),0.0); a[at(11,11,n)]=1000; b=a; set_ghosts(a,n,0,0,0,0);
    step(a,b,n,u.data(),z.data(),z.data(),dt,dx,0.0,0.0);
    check("upwind advection moves pulse downwind",std::fabs(b[at(11,12,n)]-200)<1e-9 && b[at(11,10,n)]==0);
    // 5: CCP work table
    Config cf;
    check("time-step counts match CCP table (1200, 5232, 15360, 38400)",
          48*steps_per_hour(cf,1000)==1200 && 48*steps_per_hour(cf,250)==5232 &&
          48*steps_per_hour(cf,100)==15360 && 48*steps_per_hour(cf,50)==38400);
    std::printf("%s (%d failures)\n",fails?"SELF-TEST FAILED":"ALL TESTS PASSED",fails);
    return fails?1:0;
}

int main(int argc,char** argv){
    Config cf; string data="SmogCast_Dataset", out="output";
    for(int a=1;a<argc;a++){
        string k=argv[a];
        if(k=="--test") return self_test();
        if(a+1>=argc) die("missing value for "+k);
        string val=argv[++a];
        if(k=="--data") data=val; else if(k=="--out") out=val;
        else if(k=="--hours") cf.hours=std::atoi(val.c_str());
        else if(k=="--lambda") cf.lambda=std::atof(val.c_str());
        else if(k=="--bc-east") cf.bc_east=std::atof(val.c_str());
        else die("unknown option "+k);
    }
    const auto t_total=Clock::now();
    auto t=Clock::now();
    char line[512]; double f[8];

    // ---- input: initial condition (size is inferred; grid must be square) ----
    FILE* fi=open_or_die(data+"/initial_conditions.csv","r");
    vector<double> init; int maxr=-1,maxc=-1;
    if(!std::fgets(line,sizeof line,fi)) die("empty initial file");
    vector<std::pair<int,int>> idx;
    while(std::fgets(line,sizeof line,fi)){
        parse(line,f,3); int r=(int)f[0], c=(int)f[1];
        idx.push_back({r,c}); init.push_back(f[2]); maxr=std::max(maxr,r); maxc=std::max(maxc,c);
    }
    std::fclose(fi);
    const int n=maxr+1;
    if(n<=0 || maxc!=maxr || init.size()!=(size_t)n*n) die("initial grid must be complete and square");

    // ---- input: hourly emissions and wind ----
    const size_t N=(size_t)n*n;
    vector<double> E(N*cf.hours), U(N*cf.hours), V(N*cf.hours);
    FILE* ff=open_or_die(data+"/hourly_forcing.csv","r");
    if(!std::fgets(line,sizeof line,ff)) die("empty forcing file");
    size_t rows=0;
    while(std::fgets(line,sizeof line,ff)){
        parse(line,f,6); int h=(int)f[0], r=(int)f[1], c=(int)f[2];
        if(h>=cf.hours) break;
        if(h<0||r<0||r>=n||c<0||c>=n) die("forcing index out of range");
        size_t q=(size_t)h*N+(size_t)r*n+c;
        E[q]=f[3]/3600.0; U[q]=f[4]; V[q]=f[5]; rows++;   // emission per hour -> per second
    }
    std::fclose(ff);
    if(rows!=N*cf.hours) die("forcing file is incomplete");
    const double t_input=since(t);

    const double dx=cf.domain_m/n;
    const int nsub=steps_per_hour(cf,dx);
    const double dt=3600.0/nsub;
    vector<double> cur((size_t)(n+2)*(n+2),cf.bc_bg);
    for(size_t k=0;k<init.size();k++) cur[at(idx[k].first+1,idx[k].second+1,n)]=init[k];
    vector<double> nxt=cur, pop(N); vector<int> order(N);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) pop[(size_t)i*n+j]=population(i,j,n);

    FILE* stats=open_or_die(out+"_district_stats.csv","w");
    FILE* hot=open_or_die(out+"_hotspots.csv","w");
    std::fprintf(stats,"hour,district,mean,max,popweighted,cells_over_150,cells_over_250\n");
    std::fprintf(hot,"hour,rank,row,col,pm25\n");

    double t_stencil=0, t_reduce=0;
    for(int h=0;h<cf.hours;h++){
        t=Clock::now();
        for(int s=0;s<nsub;s++){
            set_ghosts(cur,n,cf.bc_bg,cf.bc_east,cf.bc_bg,cf.bc_bg);
            set_ghosts(nxt,n,cf.bc_bg,cf.bc_east,cf.bc_bg,cf.bc_bg);
            step(cur,nxt,n,&U[h*N],&V[h*N],&E[h*N],dt,dx,cf.K,cf.lambda);
            cur.swap(nxt);
        }
        t_stencil+=since(t); t=Clock::now();
        reduce_hour(cur,n,h+1,pop,order,stats,hot);   // includes writing the hourly text
        t_reduce+=since(t);
    }
    std::fclose(stats); std::fclose(hot);
    t=Clock::now();
    FILE* fo=open_or_die(out+"_final.csv","w");
    std::fprintf(fo,"row,col,pm25\n");
    double mn=1e300,mx=-1e300;
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){
        double v=cur[at(i+1,j+1,n)]; mn=std::min(mn,v); mx=std::max(mx,v);
        if(!std::isfinite(v)) die("non-finite value (unstable)");
        std::fprintf(fo,"%d,%d,%.17g\n",i,j,v);
    }
    std::fclose(fo);
    const double t_output=since(t), total=since(t_total);
    std::printf("grid=%dx%d dx=%.1f m dt=%.3f s steps=%d updates=%.4g\n",n,n,dx,dt,nsub*cf.hours,(double)N*nsub*cf.hours);
    std::printf("final min=%.6f max=%.6f ug/m3\n",mn,mx);
    std::printf("TIMING input=%.6f stencil=%.6f reduce=%.6f output=%.6f total=%.6f\n",t_input,t_stencil,t_reduce,t_output,total);
    return 0;
}
