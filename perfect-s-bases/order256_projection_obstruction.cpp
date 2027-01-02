// Projection-template obstructions for the last two order-256 groups:
//   G = Z_4^2 x Z_2^4   and   D = Z_8 x Z_2^5.
// (s=4, m=9, perfect restricted 4-basis would have |A|=9.)
//
// For a surjective homomorphism phi: G -> H, the image multiset of a basis A
// in H must have restricted subset sums of size <=4 covering each element of H
// exactly 256/|H| times.  We enumerate all allowed 9-multisets ("templates")
// for H = Z_4, Z_8, Z_4^2, Z_8 x Z_2, and derive contradictions by combining
// all homomorphisms to Z_4 (for G) or to Z_8 and Z_8 x Z_2 (for D).
//
// Details of the linear-algebra reduction (F_2-vector spaces of masks on 9
// positions) are in ORDER256_Q10_COMPLETE.md.  Compile:
//   g++ -O3 -std=c++17 order256_projection_obstruction.cpp -o order256_projection_obstruction.exe
#include <bits/stdc++.h>
using namespace std;
using Arr = array<int,9>;

struct Group {
    vector<int> ord; int n=1,r=0; vector<int> stride, coords, addT;
    void build(vector<int> o){
        ord=o; r=(int)o.size(); n=1; stride.assign(r,0);
        for(int i=0;i<r;i++){ stride[i]=n; n*=o[i]; }
        coords.assign(n*r,0);
        for(int x=0;x<n;x++){ int t=x; for(int i=0;i<r;i++){ coords[x*r+i]=t%o[i]; t/=o[i]; } }
        addT.assign(n*n,0);
        for(int a=0;a<n;a++) for(int b=0;b<n;b++){
            int idx=0;
            for(int i=0;i<r;i++) idx+=((coords[a*r+i]+coords[b*r+i])%o[i])*stride[i];
            addT[a*n+b]=idx;
        }
    }
};

vector<array<int,4>> subIdx; vector<int> subLen;
void initSubsets(){
    auto add=[&](initializer_list<int> l){ array<int,4> a{0,0,0,0}; int k=0; for(int x:l) a[k++]=x; subIdx.push_back(a); subLen.push_back(k); };
    for(int i=0;i<9;i++) add({i});
    for(int i=0;i<9;i++) for(int j=i+1;j<9;j++) add({i,j});
    for(int i=0;i<9;i++) for(int j=i+1;j<9;j++) for(int k=j+1;k<9;k++) add({i,j,k});
    for(int i=0;i<9;i++) for(int j=i+1;j<9;j++) for(int k=j+1;k<9;k++) for(int l=k+1;l<9;l++) add({i,j,k,l});
}

bool uniformCheck(const Group& G, const Arr& v){
    int n=G.n, target=256/n;
    unsigned char cnt[256]; memset(cnt,0,n); cnt[0]=1;
    const int* ad=G.addT.data();
    for(size_t si=0; si<subIdx.size(); ++si){
        const auto& ix=subIdx[si]; int len=subLen[si];
        int s;
        if(len==1) s=v[ix[0]];
        else if(len==2) s=ad[v[ix[0]]*n+v[ix[1]]];
        else if(len==3){ s=ad[v[ix[0]]*n+v[ix[1]]]; s=ad[s*n+v[ix[2]]]; }
        else { s=ad[v[ix[0]]*n+v[ix[1]]]; s=ad[s*n+v[ix[2]]]; s=ad[s*n+v[ix[3]]]; }
        if(++cnt[s] > target) return false;
    }
    return true;
}

vector<Arr> directMultisets(const Group& G){
    vector<Arr> out; Arr cur{};
    function<void(int,int,int)> rec=[&](int st,int left,int pos){
        if(!left){ if(uniformCheck(G,cur)) out.push_back(cur); return; }
        for(int v=st;v<G.n;v++){ cur[pos]=v; rec(v,left-1,pos+1); }
    };
    rec(0,9,0);
    sort(out.begin(),out.end()); out.erase(unique(out.begin(),out.end()),out.end());
    return out;
}

uint64_t packCounts(const vector<int>& cnt){
    uint64_t key=0;
    for(size_t i=0;i<cnt.size();i++) key |= ((uint64_t)(unsigned)cnt[i]) << (4*i);
    return key;
}

// Enumerate all subspaces of F2^9 of dimension targetDim inside the allowed mask set.
// Returns true iff some subspace passes pred(W), where W is the sorted list of
// 2^targetDim masks.  Completeness: every subspace has a coset-representative branch.
template<class Pred>
bool existsSubspace(const vector<int>& Slist, const bool Sbool[512], int targetDim, Pred pred){
    unordered_set<string> seen;
    bool found=false;
    function<void(vector<int>&)> dfs = [&](vector<int>& V){
        if(found) return;
        string key; key.reserve(V.size()*2);
        for(int z:V){ key.push_back((char)(z&255)); key.push_back((char)(z>>8)); }
        if(seen.count(key)) return;
        seen.insert(key);
        int sz=(int)V.size(), dim=0; while(sz>1){ dim++; sz>>=1; }
        if(dim==targetDim){
            if(pred(V)) found=true;
            return;
        }
        for(int x:Slist){
            if(binary_search(V.begin(),V.end(),x)) continue;
            int mn=INT_MAX;
            for(int y:V) mn=min(mn,x^y);
            if(x!=mn) continue; // unique representative of the new coset
            bool ok=true;
            for(int y:V) if(!Sbool[x^y]){ ok=false; break; }
            if(!ok) continue;
            vector<int> V2=V;
            for(int y:V) V2.push_back(x^y);
            sort(V2.begin(),V2.end());
            dfs(V2);
            if(found) return;
        }
    };
    vector<int> V{0};
    dfs(V);
    return found;
}

int main(){
    initSubsets();
    // ---------- template sets ----------
    Group Z4; Z4.build({4});
    Group Z8; Z8.build({8});
    Group Z4xZ4; Z4xZ4.build({4,4});
    Group Z8xZ2; Z8xZ2.build({8,2});
    auto T4=directMultisets(Z4);            // 14
    auto T8=directMultisets(Z8);            // 41
    auto T4sq=directMultisets(Z4xZ4);       // 996
    auto T8z2=directMultisets(Z8xZ2);       // 424
    printf("templates: Z4=%zu Z8=%zu Z4^2=%zu Z8xZ2=%zu\n",
           T4.size(),T8.size(),T4sq.size(),T8z2.size());
    if(T4.size()!=14 || T8.size()!=41 || T4sq.size()!=996 || T8z2.size()!=424) return 1;

    unordered_set<uint64_t> allowed4, allowed8, allowed8z2;
    for(auto &a:T4){ vector<int> c(4,0); for(int x:a)c[x]++; allowed4.insert(packCounts(c)); }
    for(auto &a:T8){ vector<int> c(8,0); for(int x:a)c[x]++; allowed8.insert(packCounts(c)); }
    for(auto &a:T8z2){ vector<int> c(16,0); for(int x:a)c[x]++; allowed8z2.insert(packCounts(c)); }

    // sanity: allowed8 is closed under multiplication by odd units
    for(auto &a:T8){
        for(int u:{1,3,5,7}){
            vector<int> c(8,0); for(int x:a) c[(u*x)&7]++;
            if(!allowed8.count(packCounts(c))){ fprintf(stderr,"T8 not unit-closed\n"); return 1; }
        }
    }

    // ---------- obstruction for G = Z4^2 x Z2^4 ----------
    // Allowed masks for a template X in Z4^2: for every surjective hom
    // (a0,a1): Z4^2 -> Z4 and every mask w in W (the row space of the Z2^4 lifts),
    // flipping the residue a.X by +2 on positions w must give a T4 template.
    int GtemplatesChecked=0, GsubspacesTotal=0;
    for(int ti=0; ti<(int)T4sq.size(); ++ti){
        auto X=T4sq[ti];
        vector<int> x0(9),x1(9);
        for(int i=0;i<9;i++){ x0[i]=X[i]%4; x1[i]=(X[i]/4)%4; }
        // parity vectors p0,p1; and equality pairs in Z4^2
        int p0=0,p1=0;
        for(int i=0;i<9;i++){ if(x0[i]&1) p0|=1<<i; if(x1[i]&1) p1|=1<<i; }
        vector<pair<int,int>> eqpairs;
        for(int i=0;i<9;i++) for(int j=i+1;j<9;j++) if(X[i]==X[j]) eqpairs.push_back({i,j});
        vector<int> Slist; bool Sbool[512]={}; Sbool[0]=true;
        for(int mask=0; mask<512; ++mask){
            bool ok=true;
            for(int a0=0;a0<4 && ok;a0++) for(int a1=0;a1<4 && ok;a1++){
                if((a0%2==0)&&(a1%2==0)) continue; // only surjective homs to Z4
                int cnt[4]={0};
                for(int i=0;i<9;i++){
                    int r=(a0*x0[i]+a1*x1[i])&3;
                    if((mask>>i)&1) r=(r+2)&3;
                    cnt[r]++;
                }
                uint64_t key=packCounts(vector<int>{cnt[0],cnt[1],cnt[2],cnt[3]});
                if(!allowed4.count(key)) ok=false;
            }
            if(ok){ Slist.push_back(mask); Sbool[mask]=true; }
        }
        auto predG=[&](const vector<int>& W)->bool{
            // generation: p0,p1 independent modulo W
            if(binary_search(W.begin(),W.end(),p0)) return false;
            if(binary_search(W.begin(),W.end(),p1)) return false;
            if(binary_search(W.begin(),W.end(),p0^p1)) return false;
            // distinctness when two positions have the same Z4^2 projection
            for(auto [i,j]:eqpairs){
                bool sep=false;
                for(int w:W) if(((w>>i)&1)!=((w>>j)&1)){ sep=true; break; }
                if(!sep) return false;
            }
            return true;
        };
        if(existsSubspace(Slist,Sbool,4,predG)){
            fprintf(stderr,"G obstruction failed: valid subspace found for template %d\n",ti);
            return 1;
        }
        GtemplatesChecked++;
        GsubspacesTotal += Slist.size();
    }
    printf("G=Z4^2xZ2^4: checked %d Z4^2 templates, no valid 4-dim mask subspace\n",GtemplatesChecked);

    // ---------- obstruction for D = Z8 x Z2^5 ----------
    int DtemplatesChecked=0, DsubspacesFound=0;
    for(int ti=0; ti<(int)T8.size(); ++ti){
        auto T=T8[ti];
        int p=0; for(int i=0;i<9;i++) if(T[i]&1) p|=1<<i;
        vector<pair<int,int>> eqpairs;
        for(int i=0;i<9;i++) for(int j=i+1;j<9;j++) if(T[i]==T[j]) eqpairs.push_back({i,j});
        vector<int> Slist; bool Sbool[512]={}; Sbool[0]=true;
        for(int mask=0; mask<512; ++mask){
            int cnt[8]={0};
            for(int i=0;i<9;i++){
                int x=(T[i] + (((mask>>i)&1)?4:0))&7;
                cnt[x]++;
            }
            uint64_t key=packCounts(vector<int>(cnt,cnt+8));
            if(allowed8.count(key)){ Slist.push_back(mask); Sbool[mask]=true; }
        }
        auto predD=[&](const vector<int>& W)->bool{
            if(binary_search(W.begin(),W.end(),p)) return false; // generation
            for(auto [i,j]:eqpairs){
                bool sep=false;
                for(int w:W) if(((w>>i)&1)!=((w>>j)&1)){ sep=true; break; }
                if(!sep) return false;
            }
            // joint Z8 x Z2 condition for all surjective homomorphisms
            // (u odd; second coordinate c*(x mod 2)+ell(y); ell != 0)
            for(int u:{1,3,5,7}){
                for(int cbit=0;cbit<2;cbit++){
                    for(int w0:W){
                        if(w0==0) continue;
                        for(int w:W){
                            int cnt[16]={0};
                            for(int i=0;i<9;i++){
                                int x=(u*T[i] + (((w>>i)&1)?4:0))&7;
                                int b=(cbit*(T[i]&1) + ((w0>>i)&1))&1;
                                cnt[x + 8*b]++;
                            }
                            if(!allowed8z2.count(packCounts(vector<int>(cnt,cnt+16)))) return false;
                        }
                    }
                }
            }
            return true;
        };
        if(existsSubspace(Slist,Sbool,5,predD)){
            fprintf(stderr,"D obstruction failed: valid subspace found for template %d\n",ti);
            return 1;
        }
        DtemplatesChecked++;
        DsubspacesFound += 0;
    }
    printf("D=Z8xZ2^5: checked %d Z8 templates, no valid 5-dim mask subspace\n",DtemplatesChecked);
    printf("ALL PROJECTION OBSTRUCTIONS VERIFIED\n");
    return 0;
}
