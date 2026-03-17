#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stddef.h>

double massaccuracy = 1e-4;
double a_step = 1e-6;

double maxmass = 1.0;
double r = 1.0;

const double massSI = 1.989e30;
const double surtempSI = 5770;
const double rSI = 6.96e8;
const double GSI = 6.67e-11;
const double kB = 1.38e-23;
const double hydrogen = 1.6735e-27;
const double pi = 3.141592;


void getsph(double gamma, double K, size_t nshells, double **array){
    double timeint = pow((pow(rSI, 3.0) / (GSI * massSI)), 0.5);
    double Kint = K * pow(massSI, (1.0/gamma - 1.0)) * pow(rSI, (3.0 - 1.0/gamma)) * pow(timeint, -2.0/gamma);
    double surfdensint = pow(2.0 * kB * surtempSI / hydrogen * pow(timeint, 2.0) * pow(rSI, 2.0) * pow(Kint, gamma), 1.5);

    double delta_k = 0;
    double deltamass = 0;
    double delta_r = r / nshells;

    double allarray[3][nshells + 1];
    allarray[0][0] = surfdensint;
    allarray[1][0] = pow(surfdensint / Kint, gamma);
    allarray[2][0] = surtempSI;

    int l = 0;
    int previousval[2] = {NAN, NAN};
    double massabove;
    double critdens;

    while(1){
        l++;
        massabove = 0;
        for(int i=0; i<nshells; i++){
            allarray[1][i+1] = allarray[1][i] + allarray[0][i] * (maxmass - massabove) * pow((r-i*delta_r), -2) * delta_r;
            allarray[0][i+1] = Kint * pow(allarray[1][i+1], 3.0/5.0);
            massabove += 4.0 / 3.0 * pi *(pow(r-i*delta_r, 3) - pow(r-(i+1)*delta_r, 3)) * allarray[0][i];

            critdens = (maxmass - massabove) / (4.0 / 3.0 * pi * pow(r-(i+1)*delta_r, 3));

            if(allarray[0][i+1] > critdens){
                
            }
               
        }
        
    }

}

int main(){

}