#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stddef.h>

double k_accuracy = 1e-8;
double a_step = 1e-3;

double maxmass = 1.0;
double r = 1.0;
double mu = 0.5;

const double massSI = 1.989e30;
const double surtempSI = 5770;
const double rSI = 6.96e8;
const double GSI = 6.67e-11;
const double kB = 1.38e-23;
const double hydrogen = 1.6735e-27;
const double pi = 3.141592;


void getsph(double gamma, double *K, size_t nshells, double **array){
    double timeint = pow((pow(rSI, 3.0) / (GSI * massSI)), 0.5);
    double Kint = *K * pow(massSI, (1.0/gamma - 1.0)) * pow(rSI, (3.0 - 1.0/gamma)) * pow(timeint, -2.0/gamma);
    double surfdensint;

    double delta_k = 0;
    double delta_r = r / nshells;

    double allarray[3][nshells + 1];
    allarray[2][0] = surtempSI;

    int l = 0;
    int previousval[2] = {2, 2};
    double massabove;
    double critdens;
    int i;

    while(1){
        l++;
        massabove = 0;

        surfdensint = pow((1.0/mu) * kB * surtempSI / hydrogen * pow(timeint, 2.0) * pow(rSI, -2.0) * pow(Kint, gamma), 1.0/(gamma-1));
        allarray[0][0] = surfdensint;
        allarray[1][0] = pow(surfdensint / Kint, gamma);
        
        for(i=0; i<nshells; i++){
            allarray[1][i+1] = allarray[1][i] + allarray[0][i] * fabs(maxmass - massabove) * pow((r-i*delta_r), -2) * delta_r;
            allarray[0][i+1] = fabs(Kint) * pow(allarray[1][i+1], 1.0 / gamma);
            massabove += 4.0 / 3.0 * pi *(pow(r-i*delta_r, 3) - pow(r-(i+1)*delta_r, 3)) * allarray[0][i];

            if(i != (nshells - 1)){
                critdens = (maxmass - massabove) / (4.0 / 3.0 * pi * pow(r-(i+1)*delta_r, 3));

                if(allarray[0][i+1] > critdens){
                    previousval[0] = previousval[1];
                    previousval[1] = 0;
                    if((previousval[0]+previousval[1]) == 1){
                        l = 1;
                        delta_k = -fabs(Kint) * a_step * pow(l, 1.2);
                        a_step *= 0.6;
                    }
                    else{
                        delta_k = -fabs(Kint) * a_step * pow(l, 1.2);
                    }
                    break;
                }

            }

        }
        if(i == (nshells)){
            previousval[0] = previousval[1];
            previousval[1] = 1;
            if((previousval[0] + previousval[1]) == 1){
                l = 1;
                delta_k = fabs(Kint) * a_step * pow(l, 1.2);
                a_step *= 0.6;
            }
            else{
                delta_k = fabs(Kint) * a_step * pow(l, 1.2);
            }
        }

    Kint += delta_k;
    if((previousval[0] + previousval[1]) == 1){
        if(fabs(delta_k/Kint) < k_accuracy){
            break;
        }

    }
    }
    for(int j=0; j<(nshells + 1); j++){
        array[0][j] = allarray[0][j] * massSI * pow(rSI, -3.0);
        array[1][j] = allarray[1][j] * massSI / rSI * pow(timeint, -2.0);
        array[2][j] = array[1][j] * hydrogen / (kB * array[0][j]) * mu;
    }
    *K = Kint * pow(massSI, 1.0 - 1.0/gamma) * pow(rSI, 1.0/gamma - 3.0) * pow(timeint, 2.0/gamma);
}

int main(){}