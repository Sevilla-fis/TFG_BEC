#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <fftw3.h> // NUEVO

#define TOL_RES ( 1e-12 )

#define t ( 1000 ) 

#define n ( 32768 )

#define x0 ( -16.0 )

#define xn ( 16.0 )

#define h ( ( xn - x0 ) / n ) 

/*#define m ( 1.44e-25 )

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

#define beta ( kappa * sqrt( gammay * gammaz ) / ( 2 * M_PI ) ) */

#define beta 50

#define tau 0.0001

#define mu_l ((l * M_PI)/(xn - x0))

#define CADA 10 // guarda 1 de cada CADA pasos (1 = todos)

#define NSAVE ( t / CADA + 1 ) // numero de pasos guardados

void linspace(float step_init, float step_end, size_t size, float *arr) //genera un array de n puntos equiespaciados en el intervalo x0 a xn
{
    float step = (step_end-step_init)/(size);
    
    for (size_t i = 0; i <= size; i++) 
    {
        arr[i] = step_init + i*step;
    }
}

void V_I(size_t size, float *xarr, float *V) //potencial usado para la simulación
{
    float gammax=1;

    for (size_t i=0; i<size+1; i++)
    {
        V[i]=0.5*gammax*gammax*xarr[i]*xarr[i];
    }
}

void phi0(size_t size, float *x, float complex *phi0) //aproximación inicial utilizada
{
    for (size_t i=0; i<size+1; i++)
    {
        phi0[i]=1 / (powf(M_PI, 0.25)) * exp(-x[i] * x[i] / 2);
    }
}

fftwf_plan plan_dst(float complex *in, float complex *out) //DST-I de los n-1 puntos interiores (parte real e imaginaria a la vez)
{
    int N = n - 1;
    fftwf_r2r_kind kind = FFTW_RODFT00;

    return fftwf_plan_many_r2r(1, &N, 2,
        (float *)(in + 1),  NULL, 2, 1,
        (float *)(out + 1), NULL, 2, 1,
        &kind, FFTW_ESTIMATE);
}

int main()
{   
    float *xarr=malloc((n+1)*sizeof(float)), *V=malloc((n+1)*sizeof(float)); //phi_12 es porque uso el mismo puntero para phi_1 y phi_2.

    float complex *phi=malloc((n+1)*sizeof(float complex)), *phi_12=malloc((n+1)*sizeof(float complex)), *phi_st=malloc((n+1)*sizeof(float complex));

    size_t i; //Iteración temporal i es n en el articulo.

    FILE* arc = fopen("solution.csv", "w");

    if (arc == NULL) 
    {
        printf("The file is not opened.");
    }
    
    //aqui se acumulan los pasos para escribirlos al final en columnas

    float complex *todo = malloc((size_t)NSAVE * (n+1) * sizeof(float complex));

    if (todo == NULL) { perror("malloc"); return EXIT_FAILURE; }

    linspace(x0, xn, n, xarr);

    //planes de FFTW 

    fftwf_plan d1 = plan_dst(phi, phi_st), i1 = plan_dst(phi_st, phi_12);

    fftwf_plan d2 = plan_dst(phi_12, phi_st), i2 = plan_dst(phi_st, phi);

    phi0(n, xarr, phi);

    V_I(n, xarr, V);

    for(i = 0; i < t+1; i++)
    {
        phi[0] = 0; phi[n] = 0;

        fftwf_execute(d1);

        if (i % CADA == 0)
        {
            for (size_t j=0; j<n+1; j++) todo[(i/CADA)*(n+1)+j] = phi[j];
        }

        for (size_t l=1; l<n; l++) phi_st[l] *= cexp((-I * tau * mu_l * mu_l) / 4) / (2.0 * n);

        fftwf_execute(i1);

        for (size_t j=1; j<n; j++) 
        {
            phi_12[j] = cexp(-I * (V[j] + beta * cabs(phi_12[j]) * cabs(phi_12[j])) * tau) * phi_12[j];
        }

        fftwf_execute(d2);

        for (size_t l=1; l<n; l++) phi_st[l] *= cexp((-I * tau * mu_l * mu_l) / 4) / (2.0 * n);

        fftwf_execute(i2);

        printf("i=%zu \n", i);
    }

    fputs("x", arc);

    for (size_t k=0; k<NSAVE; k++) fprintf(arc, ",real_%zu,imag_%zu", k*CADA, k*CADA);

    fputs("\n", arc);

    for (size_t j=0; j<n+1; j++)
    {
        fprintf(arc, "%.8g", xarr[j]);

        for (size_t k=0; k<NSAVE; k++) fprintf(arc, ",%.5e,%.5e", creal(todo[k*(n+1)+j]), cimag(todo[k*(n+1)+j]));

        fputs("\n", arc);
    }

    free(todo);

    fclose(arc);

    fftwf_destroy_plan(d1); fftwf_destroy_plan(i1);
    
    fftwf_destroy_plan(d2); fftwf_destroy_plan(i2);

    printf("Data successfully written in file "

        "solution.csv\n");

    printf("The file is now closed.");
    
    return 1;
}
