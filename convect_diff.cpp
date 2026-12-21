#include "web/native/power_law.hpp"
#include "var.h"
#include "dif.h"
#include <iostream>
#include <vector>
#include <cmath>
#include <unistd.h>
#include <time.h>
#include <omp.h>
#include <fstream>

using namespace std;
using namespace dif;
using namespace var;

namespace {
struct FaceTerms { double Fw, Fe, Fs, Fn, Dw, De, Ds, Dn; };

FaceTerms face_terms(int i, int j)
{
    const double Dw = GAMI[i][j] * YCV[j] / XDIF[i];
    const double De = GAMI[i + 1][j] * YCV[j] / XDIF[i + 1];
    const double Ds = GAMJ[i][j] * XCV[i] / YDIF[j];
    const double Dn = GAMJ[i][j + 1] * XCV[i] / YDIF[j + 1];
    const double rw = RHO[i - 1][j] + (RHO[i][j] - RHO[i - 1][j]) * (XU[i] - X[i - 1]) / XDIF[i];
    const double re = RHO[i][j] + (RHO[i + 1][j] - RHO[i][j]) * (XU[i + 1] - X[i]) / XDIF[i + 1];
    const double rs = RHO[i][j - 1] + (RHO[i][j] - RHO[i][j - 1]) * (YV[j] - Y[j - 1]) / YDIF[j];
    const double rn = RHO[i][j] + (RHO[i][j + 1] - RHO[i][j]) * (YV[j + 1] - Y[j]) / YDIF[j + 1];
    return {rw * U[i][j] * YCV[j], re * U[i][j] * YCV[j],
            rs * V[i][j] * XCV[i], rn * V[i][j] * XCV[i], Dw, De, Ds, Dn};
}
} // namespace

void Dif::solve()
{
    const int workers = min(omp_get_max_threads(), max(L2 - 1, M2 - 1));
    std::vector<std::vector<double>> pt(workers, std::vector<double>(max(L2, M2))), qt = pt;
    power::Sweeps lines{L2, M2, T, TEMPS, B, AP, AIM, AIP, AJM, AJP, pt, qt, workers};
    lines.run();
}

double Dif::alpha_param(double f)
{
    return f > 0. ? 1. : 0.;
}  

void Dif::gamsor()
{
    for(int j = 1; j < M2; ++j)
    {
        for(int i = 1; i < L2; ++i)
        {
            CON[i][j] = 0.;
            APS[i][j] = 0.;
            RHO[i][j] = 1.;           
        }
    }
    for(int j = 1; j < M1; ++j)
    {
        for(int i = 1; i < L1; ++i)
        {
            GAMI[i][j] = 0.;
            GAMJ[i][j] = 0.; 
        }
    }
    /*for(int j = 1; j < M2; ++j)
    {
        for(int i = 1; i < L2; ++i)
        {
            CON[i][j] = - XCV[i] * YCV[j];
            APS[i][j] = 0.;
            RHO[i][j] = 1.;           
        }
    }

    for(int j = 0; j < M1; ++j)
    {
        T[1][j] = -(TIME + Y[j] * Y[j]);
    }
    
    for(int i = 0; i < L1; ++i)
    {
        T[i][1] = X[i] * X[i] - TIME;
    }

    for(int j = 1; j < M1; ++j)
    {
        for(int i = 1; i < L1; ++i)
        {
            GAMI[i][j] = 1.;
            GAMJ[i][j] = 1.;
            
        }
    }
   
    for(int i = 1; i < L1; ++i)
    {
        GAMJ[i][M1-1] = 0.;
    }

    for(int j = 1; j < M1; ++j)
    {
        GAMI[L1-1][j] = 0.;
    }
     
    for(int j = 1; j < M2; ++j)
    {
        CON[L2][j] = CON[L2][j] + 2. * YCV[j];
    } 

    for(int i = 1; i < L2; ++i)
    {
        CON[i][M2] = CON[i][M2] - 2. * XCV[i];
    } */
}

void Power_law::neighbor_coeff()
{
    #pragma omp parallel for schedule(static)
    for(int j = 1; j < M2; ++j)
    {
        for(int i = 1; i < L2; ++i)
        {
            const auto [Fw, Fe, Fs, Fn, Dw, De, Ds, Dn] = face_terms(i, j);
            AIM[i][j] = power::neighbor(Dw, Fw);
            AIP[i][j] = power::neighbor(De, -Fe);
            AJM[i][j] = power::neighbor(Ds, Fs);
            AJP[i][j] = power::neighbor(Dn, -Fn);
            const double AP0 = RHO[i][j] * XCV[i] * YCV[j] / DT;
            AP[i][j] = - APS[i][j] + AIM[i][j] + AIP[i][j]
                        + AJM[i][j] + AJP[i][j] + AP0; 
            B[i][j] = CON[i][j] + AP0 * T0[i][j];             
        }
    }  

}

void QUICK::neighbor_coeff()
{
    for(int j = 1; j < M2 ; ++j)
    {
        for(int i = 1; i < L2 ; ++i)
        {
            const auto [Fw, Fe, Fs, Fn, Dw, De, Ds, Dn] = face_terms(i, j);
            alpha_w = alpha_param(Fw);
            alpha_e = alpha_param(Fe);
            alpha_s = alpha_param(Fs);
            alpha_n = alpha_param(Fn);

            AIM[i][j] = Dw + 6./8. * alpha_w * Fw + 1./8. * alpha_e*Fe +
                        3./8. * (1. - alpha_w) * Fw; 
            AIP[i][j] = De - 3./8. * alpha_e * Fe - 6./8. *(1. - alpha_e)*Fe -
                        1./8. * (1. - alpha_w)*Fw;
            AJM[i][j] = Ds + 6./8. * alpha_s * Fs + 1./8. * alpha_n*Fn +
                        3./8. * (1. - alpha_s) * Fs;
            AJP[i][j] = Dn - 3./8. * alpha_n * Fn - 6./8. *(1. - alpha_n)*Fn -
                        1./8. * (1. - alpha_s)*Fs;
            
            AIPP[i][j] = 1./8. * (1. - alpha_e)*Fe;
            AJPP[i][j] = 1./8. * (1. - alpha_n)*Fn;                                                  
        }
    }
    for(int j = 1; j < M2 ; ++j)
    {
        for(int i = 1; i < L2 ; ++i)
        {
            AP0 = RHO[i][j] * XCV[i] * YCV[j] / DT;
            AP[i][j] = - APS[i][j] + AIM[i][j] + AIP[i][j]
                        + AJM[i][j] + AJP[i][j] + AIPP[i][j] + AJPP[i][j] + AP0; 
            B[i][j] = CON[i][j] + AP0  * T0[i][j];             
        }
    }   
}

double TVD::limiter_param(double grad)
{
    double psy;
    
    if(grad <= 0.) psy = 0.;
    else if(grad > 0. && grad <= (1. / (2.+1.)) ) psy = (2. * grad) / 2.;
    else if(grad > (1./(2.+1.)) && grad <= 0.5) psy = 0.5 - grad / 2.;
    else if(grad > 0.5 && grad <= (2. / (2. + 1.)) ) psy = grad / 2.;
    else if(grad > (2. / (2. + 1.)) && grad <= 1.) psy = ((1.- grad) * 2.) / 2.;
    else if(grad >= 1.) psy = 0; 

    return psy;
}

void TVD::neighbor_coeff()
{
    for( int j = 1; j < M2 ; ++j)
    {
        for( int i = 1; i < L2 ; ++i)
        {
            const auto [Fw, Fe, Fs, Fn, Dw, De, Ds, Dn] = face_terms(i, j);
            max_Fw = dmax1(0., Fw);
            max_Fe = dmax1(0., -Fe);
            max_Fs = dmax1(0., Fs);
            max_Fn = dmax1(0., -Fn);
            
            alpha_w = alpha_param(Fw);
            alpha_e = alpha_param(Fe);
            alpha_s = alpha_param(Fs);
            alpha_n = alpha_param(Fn);
            
            AIM[i][j] = Dw + max_Fw;
            AIP[i][j] = De + max_Fe;
            AJM[i][j] = Ds + max_Fs;
            AJP[i][j] = Dn + max_Fn;
 
            grad_nm = (T[i][j + 1] - T[i][j + 1]) / (T[i][j + 1] - T[i][j]); 
            grad_sp = (T.at(i).at(j - 1) - T.at(i).at(j - 1)) / (T.at(i).at(j) - T.at(i).at(j - 1));
            grad_em = (T.at(i + 1).at(j) - T.at(i + 1).at(j)) / (T.at(i + 1).at(j) - T.at(i).at(j));
            grad_wp = (T.at(i - 1).at(j) - T.at(i - 1).at(j)) / (T.at(i).at(j) - T.at(i - 1).at(j));
            grad_wm = (T.at(i + 1).at(j) - T.at(i).at(j)) / (T.at(i).at(j) - T.at(i - 1).at(j));
            grad_ep = (T.at(i).at(j) - T.at(i - 1).at(j)) / (T.at(i + 1).at(j) - T.at(i).at(j));
            grad_sm = (T[i][j - 1] - T[i][j]) / (T[i][j] - T[i][j - 1]);
            grad_np = (T[i][j] - T[i][j - 1]) / (T[i][j + 1] - T[i][j]);
           

            psy_wp = limiter_param(grad_wp);
            psy_wm = limiter_param(grad_wm);
            psy_ep = limiter_param(grad_ep);
            psy_em = limiter_param(grad_em);
            psy_sm = limiter_param(grad_sm);
            psy_sp = limiter_param(grad_sp);
            psy_nm = limiter_param(grad_nm);
            psy_np = limiter_param(grad_np);

            CON[i][j] = 0.5 * Fe * ((1. - alpha_e) * psy_em - alpha_e * psy_ep) * 
                        (T[i + 1][j] - T[i][j]) + 
                        0.5 * Fw * (alpha_w * psy_wp - (1. - alpha_w) * psy_wm)  *
                        (T[i][j] - T[i - 1][j]) +
                        0.5 * Fn * ((1. - alpha_n) * psy_nm - alpha_n * psy_np) * 
                        (T[i][j + 1] - T[i][j]) + 
                        0.5 * Fs * (alpha_s * psy_sp - (1. - alpha_s) * psy_sm)  *
                        (T[i][j] - T[i][j - 1]);

        }
    }
    
    for(int j = 1; j < M2; ++j)
    {
        for(int i = 1; i < L2; ++i)
        {
            AP0 = RHO[i][j] * XCV[i] * YCV[j] / DT;
            AP[i][j] = - APS[i][j] + AIM[i][j] + AIP[i][j]
                        + AJM[i][j] + AJP[i][j] + AP0; 
            B[i][j] = CON[i][j] + AP0 * T0[i][j];             
        }
    }  
}

vector<double> operator *(const vector< double> &x,const  vector<double> &y)
{
    vector<double> _temp = x;
    _temp.resize(x.size());
    
    for (int i = 0; i < _temp.size() && i < y.size(); i++) 
    {
        _temp[i] *= y[i];
    }
    
    return _temp;
}

vector<double> operator -(const vector< double> &x,const  vector<double> &y)
{
    vector<double> _temp = x;
    _temp.resize(x.size());
    
    for (int i = 0; i < _temp.size() && i < y.size(); i++) 
    {
        _temp[i] -= y[i];
    }
    
    return _temp;
}

vector<double> operator -(const vector< double> &x, double y)
{
    vector<double> _temp = x;
    _temp.resize(x.size());
    
    for (int i = 0; i < _temp.size(); i++) 
    {
        _temp[i] -= y;
    }
    
    return _temp;
}

double dmax1(double x, double y)
{
    return (x > y) ? x : y;
}

vector <double> fan(const vector <double>  &x, const  vector <double>  &y,  double z)
{
    vector<double> _temp(L1);
    _temp = x*x - y*y - z ;
    return _temp;
}

void start()
{
    XL = 0., XLR = 1.;
    YL = 0., YLR = 1.;
    TIME = 0., DT = 0.001;
    
    L2 = L1 - 1;
    M2 = M1 - 1;    
    
    grid1(L1, XL, XLR, XU, X);
    grid1(M1, YL, YLR, YV, Y);

    for(int i = 1; i < L1; ++i)
    {
        XDIF[i] = X[i] - X[i - 1];       
    }   
    
    for(int i = 1; i < L2; ++i)
    {
        XCV[i] = XU[i + 1] - XU[i];
    }
    
   
    for (int j = 1; j < M1; ++j)
    {
        YDIF[j] = Y[j] - Y[j - 1];
    }
  
    
    for (int j = 1; j < M2; ++j)
    {
        YCV[j] = YV[j + 1] - YV[j];
    }

    for(int j = 0; j < M1; ++j)
    {
        for(int i = 0; i < L1; ++i)
        {
            RHO[i][j] = 1.;
            T0[i][j] = 0.;
            T[i][j] = T0[i][j];
        }
    }
    for(int j = 0; j < M1; ++j)
    {
        T[0][j] = 100.;
    }
    for(int i = 0; i < L1; ++i)
    {
        T[i][M1 - 1] = 100.;
    }

    for(int j = 0; j < M1; ++j)
    {
        for(int i = 0; i < L1; ++i)
        {
            Ta[i][j] = 100.;
        }
    }
    
    for(int j = 0; j < M1; ++j)
    {
        for(int i = 0; i < L1; ++i)
        {
            if(i > j) Ta[i][j] = 0.;
        }
    }

    for(int j = 0; j < M1; ++j)
    {
        for(int i = 0; i < L1; ++i)
        {
            V[i][j] = 2.;
            U[i][j] = 2.;
            
        }
    }

    /*for(int j = 0; j < M1; ++j)
    {
        for(int i = 0; i < L1; ++i)
        {
            T0[i][j] = X[i] * X[i] - Y[j] * Y[j];
            T[i][j] = T0[i][j];
        }
    }
    
    for(int j = 0; j < M1; ++j)
    {
        for(int i = 0; i < L1; ++i)
        {
            V[i][j] = X[i];
            U[i][j] = Y[j];
            
        }
    }
    
    for(int j = 0; j < M1; ++j)
    {
        T[L1 - 1][j] = T[L2][j] + 2. * (X[L1] - X[L2]);
    }
      
    for(int i = 0; i < L1; ++i)
    {
        T[i][M1 - 1] = T[i][M2] - 2. * (Y[M1] - Y[M2]);
    } */ 
}

void grid1(int n,  double a, double b, vector <double> &cv, vector <double> &node)
{
    DX = b / double(n - 2);
    cv[1] = a;
    
    for(int i = 2; i < n; ++i)
    {
        cv[i] = cv[i - 1] + DX;
    }
    
    node[0] = cv[1];

    for(int i = 1;i < n - 1; ++i)
    {
        node[i] = 0.5*(cv[i + 1] + cv[i]);
    }
    
    node[n - 1] = cv[n - 1];
}

void output()
{
    delT = 0.;
    delT1 = 0.;
    int k = 0;
    for(int j = 0; j < M1; ++j)
    {
        for(int i = 0; i < L1; ++i)
        {
            //RET = fan(X,Y,TIME);   
            delT = dmax1(delT, fabs(T[i][j] -  Ta[i][j]));
            if (Ta[i][j] != 0.) delT1 = dmax1(delT1, 100. * fabs((T[i][j] -  Ta[i][j]) /  Ta[i][j]));
        }
    }
    
    cout.setf(ios::scientific);
    cout <<"TIME \t\t " " T(1,1) \t\t " " Tan(1,1) \t\t " " delt \t\t " " delt1" << "\n" 
    << TIME << "\t"<< T[1][1] << " \t\t " <<  Ta[1][1] << "\t\t" << delT << "\t" << delT1 << endl;
}

void rt()
{
    RMAX = 0.;
    
    for(int j = 1; j < M2; ++j)
    {
        for(int i = 1; i < L2; ++i)
        {
            RMAX = dmax1(RMAX, fabs(T[i][j] - T1[i][j]) / max(1., fabs(T1[i][j])));
        }
    }
    std::cout << RMAX << endl;
}

void allfile()
{
    ofstream ost;
    ost.setf(ios::scientific);
    ost.open("all.dat");
    ost << "VARIABLES = X, Y, T, Ta, delT" << endl;
    ost << "zone i = " << L2 - 1 << ", j = 1, f=point " << endl;
    
    /*for(int j = 1; j < M2; ++j)
    {
        for(int i = 1; i < L2; ++i)
        {  
            RET[i] = X[i]*X[i] - Y[j]*Y[j] - TIME;
            ost << X[i] << "\t" << Y[j] << "\t" << T[i][j] << "\t\t" << 
            RET[i]  << "\t\t" << fabs(T[i][j] - RET[i] ) << endl; 
        }
    }*/
    int j = M2 - 1;
    for(int i = 1; i < L2; ++i)
    { 
            ost << X[i] << "\t" << Y[j] << "\t" << T[i][j] << "\t\t" << 
            Ta[i][j]  << "\t\t" << fabs(T[i][j] - Ta[i][j] ) << endl; 
            --j;
    }
    ost.close();
}

int main()
{
    double ftime, etime, exec_time;
    Power_law pw;
    start();
    ftime = omp_get_wtime(); 

    while(TIME <= (alltime - 0.5 * DT))
    {
        TIME += DT;
        RMAX = 1.;
        
        int iterations = 0;
        while (RMAX > eps)
        {    
           if (++iterations > 4096) return 1;
           T1 = T;
           pw.gamsor();
           pw.neighbor_coeff();
           pw.solve();
           rt();
        }
        output();

        T0 = T;       
    }
   
    etime = omp_get_wtime();
    exec_time = etime - ftime; 
    cout << "\n" << "All taken time " << exec_time << endl;
    allfile();
    
    return 0;
}

