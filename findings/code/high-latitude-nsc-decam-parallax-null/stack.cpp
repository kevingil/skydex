#include <cstdint>
#include <cmath>
#include <algorithm>
#include <cstring>
// 15 discovery maps. Encoded pixel = valid * 2048 + clipped score * 12.
extern "C" void stack(int16_t* data,int stride,int width,int height,int nt,int* offset,int16_t* maxscore,int* arg){
 const int N=15;
 int16_t threshold[16]; for(int i=0;i<=N;i++) threshold[i]=i<9?2000:ceil(7.*12.*sqrt(i));
 for(int k=0;k<nt;k++){
  const int* b=offset+N*k;
  const int16_t* ptr[N];
  for(int j=0;j<N;j++)ptr[j]=data+b[j];
  for(int y=0;y<height;y++){
   const int n=y*stride;
   for(int x=0;x<width;x+=32){
    alignas(64) int16_t tmp[32]={0};
    for(int j=0;j<N;j++){
     auto p=ptr[j]+n+x;
     #pragma GCC ivdep
     for(int u=0;u<32;u++)tmp[u]+=p[u];
    }
    unsigned any=0;
    #pragma omp simd reduction(|:any)
    for(int u=0;u<32;u++){
     int16_t t=tmp[u]; int16_t count=(t+1024)>>11;
     int16_t score=t-(count<<11);
     any|=(count>=9 && score>=252);
    }
    if(!any)continue;
    for(int u=0;u<32;u++){
     int t=tmp[u],count=(t+1024)>>11,score=t-(count<<11);
     if(score<threshold[count])continue;
     int id=y*width+x+u;
     int rank=round(100.*score/sqrt(count));
     if(rank>maxscore[id]){maxscore[id]=rank;arg[id]=k;}
    }
   }
  }
 }
}
