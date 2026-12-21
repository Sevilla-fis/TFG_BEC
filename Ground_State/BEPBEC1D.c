#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

#define TOL_RES ( 1e-12 )

#define t ( 20000 )

#define n ( 100 )

#define x0 ( -16.0 )

#define xn ( 16.0 )

#define h ( ( xn - x0 ) / n ) 

#define m ( 1.44e-25 )

#define wx ( 20 * M_PI )

#define wy ( 20 * M_PI )

#define wz ( 20 * M_PI )

#define hplanck ( 1.05e-34 )

#define gammay ( wy / wx )

#define gammaz ( wz / wx )

#define xs ( sqrt( hplanck / ( m * wx ) ) )

#define N ( 133592.87 ) //Valor ejemplificativo para que beta=400, no tiene significado físico real

#define as ( 5.1e-9 )

#define kappa ( ( 4 * M_PI * as * N ) / xs )

#define beta ( kappa * sqrt( gammay * gammaz ) / ( 2 * M_PI ) )

#define tau 0.05

double minimum(size_t size, double *arr)
{
    double min=arr[0];

    for (size_t i=0; i<size; i++)
    {
        if (arr[i]<min)
        {
            min=arr[i];
        }

    }

    return min;
}

double maximum(size_t size, double *arr)
{
    double max=arr[0];

    for (size_t i=0; i<size; i++)
    {
        if (arr[i]>max)
        {
            max=arr[i];
        }

    }

    return max;
}

void linspace(double step_init, double step_end, size_t size, double *arr) //genera un array de n puntos equiespaciados en el intervalo x0 a xn
{
    double step = (step_end-step_init)/(size);
    
    for (size_t i = 0; i <= size; i++) 
    {
        arr[i] = step_init + i*step;
    }
}

void V_I(size_t size, double *xarr, double *V) //potencial usado para la simulación
{
    double gammax=1;

    for (size_t i=0; i<size+1; i++)
    {
        V[i]=0.5*gammax*gammax*xarr[i]*xarr[i];
    }
}

void phi0(size_t size, double *x, double *phi0) //aproximación inicial utilizada
{
    for (size_t i=0; i<size+1; i++)
    {
        phi0[i]=pow(M_PI,-0.25)*exp(-(x[i]*x[i])/2);
    }
}

double num_norm_trap(size_t size, double low_bound, double upp_bound, double *f) //metodo para calcular la norma mediante la integral por trapecios
{
    double sumf=0;

    double step=(upp_bound-low_bound)/size;

    for (size_t i=1; i<size;i++)
    {
        sumf=sumf+f[i]*f[i];
    }

    return sqrt(step/2*(f[0]*f[0]+2*sumf+f[size]*f[size]));
}

int main()
{
    clock_t inicio = clock();

    double bmax, bmin, E1=0, E2=0, phi_st_mod, xarr[n+1], phi[n+1], phi_new[n+1], deltaphi[n+1], V[n+1], phi1_vec[n+1];

    double phi_st[n+1], G_st[n+1], G[n+1], b[n+1], phi_m[n+1], stab[n+1][n+1];

    double max = 1;

    double alpha; 

    for(size_t i = 0; i<n+1; i++) {for(size_t j = 0; j<n+1; j++) stab[i][j] = sin(j * M_PI * i / n);}

    linspace(-16, 16, n, xarr);

    phi0(n, xarr, phi);

    V_I(n, xarr, V);

    size_t i=0;

    phi[0]=0; phi[n]=0;

    while (max >= TOL_RES) 
    {        
        for (size_t j=0; j<n+1; j++) b[j] = V[j] + beta * phi[j] * phi[j];

        bmax = maximum(n-1, b+1);

        bmin = minimum(n-1, b+1);

        alpha = 0.5 * ( bmax + bmin );

        for (size_t l=1; l<n; l++)
        {
            phi_st[l] = 0;

            for (size_t j=1; j<n; j++) phi_st[l] += phi[j] * stab[l][j];

            phi_st[l] *= 2.0 / n;
        }

        for (size_t j=0; j<n+1; j++) phi_m[j] = phi[j];

        double err = 1;

        while (err >= TOL_RES)
        {
            G[0] = 0; G[n] = 0;

            for (size_t j=1; j<n; j++) G[j] = ( alpha - V[j] - beta * phi[j] * phi[j] ) * phi_m[j];

            for (size_t l=1; l<n; l++)
            {
                G_st[l] = 0;

                for (size_t j=1; j<n; j++) G_st[l] += G[j] * stab[l][j];

                G_st[l] *= 2.0 / n;
            }

            for (size_t j=0; j<n+1; j++) phi1_vec[j] = 0;

            for (size_t l=1; l<n; l++)
            {
                double mu = ( l * M_PI ) / ( xn - x0 );

                double coef = ( 2.0 / (2.0 + tau * ( 2.0* alpha + mu * mu ) ) ) * ( phi_st[l] + tau * G_st[l] );

                for (size_t j=1; j<n; j++) phi1_vec[j] += coef * stab[l][j];
            }

            for (size_t j=0; j<n+1; j++) deltaphi[j] = fabs(phi1_vec[j] - phi_m[j]);

            err = maximum(n, deltaphi);

            for (size_t j=0; j<n+1; j++) phi_m[j] = phi1_vec[j];
        }

        double nrm = num_norm_trap(n, x0, xn, phi1_vec);

        for (size_t j=0; j<n+1; j++)
        {
            phi_new[j] = phi1_vec[j]/nrm; 
            
            deltaphi[j]=fabs(phi_new[j]-phi[j]);
        } 
        
        max=maximum(n, deltaphi);
        
        for (size_t k=0; k<n+1; k++) phi[k]=phi_new[k];

        i++;
    }

    for (size_t k=0; k<n+1; k++) E2 += V[k]*phi[k]*phi[k]+beta/2*phi[k]*phi[k]*phi[k]*phi[k];

    for (size_t l=1; l<n; l++)
    {
        double mu = ( l * M_PI ) / ( xn - x0 );

        phi_st_mod = 0;

        for (size_t j=1; j<n; j++) phi_st_mod += phi[j] * stab[l][j];

        phi_st_mod *= 2.0 / n;

        E1 += ( mu * mu * phi_st_mod * phi_st_mod);
    } 

    printf("iteraciones=%zu  E_final=%.10f\n", i, ( ( xn-x0 ) / 4 ) * E1 + h * E2);

    clock_t fin = clock();
    
    double segundos = (double)(fin - inicio) / CLOCKS_PER_SEC;
    
    printf("Tiempo: %.3f s\n", segundos);


    return 1;
}

