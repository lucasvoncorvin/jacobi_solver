
#include "functions.h"
#include <cmath>

using namespace std;

inline int ij2l(const int i, const int j, const int Nx) {
   return (j-1)*(Nx-1)+(i-1);
}

int solveJacobi2D_B(const int nnz
                   ,const int N
                   ,const int * const cooRow
                   ,      int * const csrRow
                   ,const int * const cooCol
                   ,const double * const cooMat
                   ,const double* const rhs
                   ,const double TOL,const int MAX_ITERS
                   ,double* const sol
                   ,double& res, int& iters
                   ,double* const aux
                   ,ofstream& LOG_FILE){

  return EXIT_SUCCESS;

};

int solveJacobi2D_C(const double L
                   ,const int NX, const int NY
                   ,const double TOL,const int MAX_ITERS
                   ,double* const sol
                   ,const double* const rhs
                   ,double& res , int& iters
                   ,double* const aux
                   ,std::ofstream& LOG_FILE) {
   
   //Here just setting the grid spacing values
   const double DX= L/static_cast<double>(NX);
   const double DY= L/static_cast<double>(NY);
   const double DXSQ= DX*DX;
   const double DYSQ= DY*DY;

   //coefficients
   const double a10=1.0/DYSQ;
   const double a01=1.0/DXSQ;
   const double a11=-2.0*(1.0/DXSQ+1.0/DYSQ);
   const double a21=a01;
   const double a12=a10;

   
   //setting the initial residual and iteration counter
   res=2*TOL;
   iters=0;
   
   while(res>TOL && iters<MAX_ITERS){

      res=0.0; //setting the residual to zero before the iteration
      //LOG_FILE << "main nested loop Jacobi 2D C" << endl;
      //inside the grid (not boundary)
      for(int j=2; j<NY-1; ++j){
         for(int i=2; i<NX-1; ++i){
            const int center=ij2l(i,j,NX);
            const int north=ij2l(i,j+1,NX);
            const int south=ij2l(i,j-1,NX);
            const int east=ij2l(i+1,j,NX);
            const int west=ij2l(i-1,j,NX);

            double sum=0.0;
            sum+=a01*(sol[west]);
            sum+=a12*(sol[north]);
            sum+=a21*(sol[east]);
            sum+=a10*(sol[south]);

            //rhs[center]=0.0;
            aux[center]=(rhs[center]-sum)/a11;
            res+=pow((rhs[center]-a11*sol[center]-sum),2);
         }
      }

      //exceptions in the west boundary
      //LOG_FILE << "west boundary Jacobi 2D C" << endl;
      {const int i=1;
         for(int j=2; j<NY-1; ++j){
            const int center=ij2l(i,j,NX);
            const int north=ij2l(i,j+1,NX);
            const int south=ij2l(i,j-1,NX);
            const int east=ij2l(i+1,j,NX);
            //const int west=ij2l(i-1,j,NX);

            double sum=0.0;
            //sum+=a01*(sol[west]);
            sum+=a12*(sol[north]);
            sum+=a21*(sol[east]);
            sum+=a10*(sol[south]);
            
            //rhs[center]=0.0;
            aux[center]=(rhs[center]-sum)/a11;
            res+=pow((rhs[center]-a11*sol[center]-sum),2); //updating the residual
         }
      }

      //exceptions in the east boundary
      //LOG_FILE << "east boundary Jacobi 2D C" << endl;
      {const int i=NX-1;
         for(int j=2; j<NY-1; ++j){
            const int center=ij2l(i,j,NX);
            const int north=ij2l(i,j+1,NX);
            const int south=ij2l(i,j-1,NX);
            //const int east=ij2l(i+1,j,NX);
            const int west=ij2l(i-1,j,NX);

            double sum=0.0;
            sum+=a01*(sol[west]);
            sum+=a12*(sol[north]);
            //sum+=a21*(sol[east]);
            sum+=a10*(sol[south]);
            
            //rhs[center]=0.0;
            aux[center]=(rhs[center]-sum)/a11;
            res+=pow((rhs[center]-a11*sol[center]-sum),2); //updating the residual
         }
      }

      //exceptions in the south boundary
      //LOG_FILE << "south boundary Jacobi 2D C" << endl;
      {const int j=1;
         for(int i=2; i<NX-1; ++i){
            const int center=ij2l(i,j,NX);
            const int north=ij2l(i,j+1,NX);
            //const int south=ij2l(i,j-1,NX);
            const int east=ij2l(i+1,j,NX);
            const int west=ij2l(i-1,j,NX);

            double sum=0.0;
            sum+=a01*(sol[west]);
            sum+=a12*(sol[north]);
            sum+=a21*(sol[east]);
            //sum+=a10*(sol[south]);

            //rhs[center]=0.0;
            aux[center]=(rhs[center]-sum)/a11;
            res+=pow((rhs[center]-a11*sol[center]-sum),2); //updating the residual
         }
      }

      //exceptions in the north boundary
      //LOG_FILE << "north boundary Jacobi 2D C" << endl;
      {const int j=NY-1;
         for(int i=2; i<NX-1; ++i){
            const int center=ij2l(i,j,NX);
            //const int north=ij2l(i,j+1,NX);
            const int south=ij2l(i,j-1,NX);
            const int east=ij2l(i+1,j,NX);
            const int west=ij2l(i-1,j,NX);

            double sum=0.0;
            sum+=a01*(sol[west]);
            //sum+=a12*(sol[north]);
            sum+=a21*(sol[east]);
            sum+=a10*(sol[south]);

            //rhs[center]=0.0;
            aux[center]=(rhs[center]-sum)/a11;
            res+=pow((rhs[center]-a11*sol[center]-sum),2); //updating the residual
         }
      }

      //exceptions in the south-west boundary
      //LOG_FILE << "south-west boundary Jacobi 2D C" << endl;
      {const int j=1;
         {const int i=1;
            const int center=ij2l(i,j,NX);
            const int north=ij2l(i,j+1,NX);
            //const int south=ij2l(i,j-1,NX);
            const int east=ij2l(i+1,j,NX);
            //const int west=ij2l(i-1,j,NX);

            double sum=0.0;
            //sum+=a01*(sol[west]);
            sum+=a12*(sol[north]);
            sum+=a21*(sol[east]);
            //sum+=a10*(sol[south]);

            //rhs[center]=0.0;
            aux[center]=(rhs[center]-sum)/a11;
            res+=pow((rhs[center]-a11*sol[center]-sum),2); //updating the residual
         }
      }

      //exceptions in the north-west boundary
      //LOG_FILE << "north-west boundary Jacobi 2D C" << endl;
      {const int j=NY-1;
         {const int i=1;
            const int center=ij2l(i,j,NX);
            //const int north=ij2l(i,j+1,NX);
            const int south=ij2l(i,j-1,NX);
            const int east=ij2l(i+1,j,NX);
            //const int west=ij2l(i-1,j,NX);

            double sum=0.0;
            //sum+=a01*(sol[west]);
            //sum+=a12*(sol[north]);
            sum+=a21*(sol[east]);
            sum+=a10*(sol[south]);

            //rhs[center]=0.0;
            aux[center]=(rhs[center]-sum)/a11;
            res+=pow((rhs[center]-a11*sol[center]-sum),2); //updating the residual
         }
      }

      //exceptions in the south-east boundary
      //LOG_FILE << "south-east boundary Jacobi 2D C" << endl;
      {const int j=1;
         {const int i=NX-1;
            const int center=ij2l(i,j,NX);
            const int north=ij2l(i,j+1,NX);
            //const int south=ij2l(i,j-1,NX);
            //const int east=ij2l(i+1,j,NX);
            const int west=ij2l(i-1,j,NX);

            double sum=0.0;
            sum+=a01*(sol[west]);
            sum+=a12*(sol[north]);
            //sum+=a21*(sol[east]);
            //sum+=a10*(sol[south]);

            //rhs[center]=0.0;
            aux[center]=(rhs[center]-sum)/a11;
            res+=pow((rhs[center]-a11*sol[center]-sum),2); //updating the residual
         }
      }

      //exceptions in the north-east boundary
      //LOG_FILE << "north-east boundary Jacobi 2D C" << endl;
      {const int j=NY-1;
         {const int i=NX-1;
            const int center=ij2l(i,j,NX);
            //const int north=ij2l(i,j+1,NX);
            const int south=ij2l(i,j-1,NX);
            //const int east=ij2l(i+1,j,NX);
            const int west=ij2l(i-1,j,NX);

            double sum=0.0;
            sum+=a01*(sol[west]);
            //sum+=a12*(sol[north]);
            //sum+=a21*(sol[east]);
            sum+=a10*(sol[south]);

            //rhs[center]=0.0;
            aux[center]=(rhs[center]-sum)/a11;
            res+=pow((rhs[center]-a11*sol[center]-sum),2); //updating the residual
         }
      }
      res=sqrt(res); //finalizing the residual computation
      ++iters;
      //updating the solution
      //LOG_FILE << "updating solution Jacobi 2D C" << endl;
      for(int j=1; j<NY; ++j){
         for(int i=1; i<NX; ++i){
            const int center=ij2l(i,j,NX);
            sol[center]=aux[center];
         }
      }   
   }
   if (iters < MAX_ITERS) {
      LOG_FILE << "Successfull convergence" << endl;
      LOG_FILE << " - residual achieved " << res << endl;
      LOG_FILE << " - iterations " << iters << endl;
      return EXIT_SUCCESS;
   } else { 
      LOG_FILE << "Failure of convergence procedure" << endl;
      LOG_FILE << " - residual achieved " << res << endl;
      LOG_FILE << " - iterations " << iters << endl;
      return EXIT_FAILURE;
   }
   //return EXIT_SUCCESS;
}

