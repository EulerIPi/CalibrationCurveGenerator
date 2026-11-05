// Interpolação por spline cúbica
#include <vector>
#include <stdexcept>
#include <cmath>
#include <stdint.h>

class CubicSpline {
private:
    // Pontos originais
    std::vector<double> x;   // nós
    std::vector<double> y;   // valores
    unsigned int n;
    // Coeficientes da spline em cada intervalo
    // S_i(x) = a_i + b_i dx + c_i dx² + d_i dx³
    std::vector<double> a, b, c, d;

public:
    // Construtor: calcula todos os coeficientes
    CubicSpline(const std::vector<double>& x_, const std::vector<double>& y_) : x(x_), y(y_){
        // Verificação básica
        if (x.size() != y.size() || x.size() < 2) throw std::invalid_argument("Dados inválidos");

        n = x.size() - 1; // número de intervalos
        a = y;               // a_i = y_i
        b.resize(n);
        c.resize(n+1);
        d.resize(n);

        //Caso linear simples
        if(n == 1){
            b[0] = (y[1]-y[0])/(x[1]-x[0]);
            c[0] = 0;
            d[0] = 0;
            return;
        }

        // h_i = largura de cada intervalo
        std::vector<double> h(n);
        for(unsigned int i = 0; i < n; i++){
            h[i] = x[i+1] - x[i];
            if(h[i] <= 0) throw std::runtime_error("x nao estritamente crescente");
        }
        // Montagem do lado direito do sistema tridiagonal
        std::vector<double> alpha(n);
        for(unsigned int i = 1; i < n; i++) alpha[i] = (3.0/h[i]) * (a[i+1] - a[i]) - (3.0/h[i-1]) * (a[i] - a[i-1]);

        // Algoritmo de Thomas (resolver sistema tridiagonal)
        std::vector<double> l(n+1), mu(n+1), z(n+1);

        // Condição natural: segunda derivada zero na borda esquerda
        l[0] = 1.0;
        mu[0] = 0.0;
        z[0] = 0.0;

        // Eliminação progressiva
        for(unsigned int i = 1; i < n; i++) {
            l[i] = 2.0*(x[i+1] - x[i-1]) - h[i-1]*mu[i-1];
            mu[i] = h[i] / l[i];
            z[i] = (alpha[i] - h[i-1]*z[i-1]) / l[i];
        }

        // Condição natural na direita
        l[n] = 1.0;
        z[n] = 0.0;
        c[n] = 0.0;

        // Substituição regressiva
        for(int j = n-1; j >= 0; j--) {
            c[j] = z[j] - mu[j]*c[j+1];

            b[j] = (a[j+1]-a[j]) / h[j] - h[j]*(c[j+1] + 2.0*c[j]) / 3.0;

            d[j] = (c[j+1] - c[j]) / (3.0*h[j]);
        }
    }

    double numericValue(double x_query, int k) const {

        if(k < -3) return 0.0;//Derivada de ordem maior que 3 é 0.

        // localizar intervalo
        unsigned int i = n - 1;
        
        if(x_query <= x[0]){
            i = 0;
        }else if(x_query >= x[n]){
            i = n-1;
        }else{
            unsigned int low = 0, high = n;
            while(high - low > 1){
                unsigned int mid = (low + high)/2;
                if(x[mid] <= x_query){
                    low = mid;
                }else{
                    high = mid;
                }
            }
            i = low;
        }

        double dx = x_query - x[i];

        // -------- CASO k = 0 --------
        switch(k){
        case 0:
            return a[i] + dx*(b[i] + dx*(c[i] + d[i]*dx));
        
        // -------- DERIVADAS --------
        case -1:
            return b[i] + dx*(2*c[i] + 3*d[i]*dx);
        case -2:
            return 2*c[i] + 6*d[i]*dx;
        case -3:
            return 6*d[i];

        // -------- INTEGRAIS --------
        default:
            std::vector<double> A, B, C, D, constIntegration;
            double fatorial[4] = {1,1,1,1};
            A.resize(i+1);
            B.resize(i+1);
            C.resize(i+1);
            D.resize(i+1);
            constIntegration.resize(n);
            for(uint8_t g = 0; g < 4; g++){
                for(unsigned int j = 1; j <= k; j++){//Calcula os fatoriais, para A é (0+1)*(0+2)...(0+k), para B é (1+1)*(1+2)...(1+k) e assim por diante
                    fatorial[g] *= (j + g);
                }
            }
            for(unsigned int j = 0; j <=i; j++){//Divide cada coeficiente pelo seu respectivo "fatorial"
                A[j] = a[j]/fatorial[0];
                B[j] = b[j]/fatorial[1];
                C[j] = c[j]/fatorial[2];
                D[j] = d[j]/fatorial[3];
            }
            constIntegration[0] = 0;
            for(unsigned int j = 0; j < i; j++){//Calcula os coeficientes de integração usando: Const_i+1 = F_i(x_i+1) + Const_i
                double delta = x[j+1] - x[j];
                constIntegration[j+1] = pow(delta, k)*(A[j] + delta*(B[j] + delta*(C[j] + delta*D[j]))) + constIntegration[j];
            }
            return pow(dx, k)*(A[i] + dx*(B[i] + dx*(C[i] + dx*D[i]))) + constIntegration[i];//Retorna o valor pedido.
        }
    }

    void Coeficients(std::vector<std::vector<double>>& out, const int k){//Vetor de saída: out0 + out1*x + out2*x²..., grau da integral (k<0 é derivada)
        if(k < -3){
            out.assign(1, std::vector<double>(1, 0.0));//Derivada menor que 3 é 0.0
            return;
        }

        out.assign(4+k, std::vector<double>(n+1, 0.0));//redimensiona out para 4+k X n+1

        // -------- CASO k = 0 --------
        switch(k){
        case 0:
            for(unsigned int j = 0; j < n; j++){
                out[0][j] = a[j];
                out[1][j] = b[j];
                out[2][j] = c[j];
                out[3][j] = d[j];
            }     
        break;   
        // -------- DERIVADAS --------
        case -1:
            for(unsigned int j = 0; j < n; j++){
                out[0][j] = b[j];
                out[1][j] = 2*c[j];
                out[2][j] = 3*d[j];
            }
        break;
        case -2:
            for(unsigned int j = 0; j < n; j++){
                out[0][j] = 2*c[j];
                out[1][j] = 6*d[j];
            }
        break;
        case -3:
            for(unsigned int j = 0; j < n; j++){
                out[0][j] = 6* d[j];
            }
        break;

        // -------- INTEGRAIS --------
        default:
            double fatorial[4] = {1,1,1,1};
            for(uint8_t g = 0; g < 4; g++){
                for(unsigned int j = 1; j <= k; j++){//Calcula os fatoriais, para A é (0+1)*(0+2)...(0+k), para B é (1+1)*(1+2)...(1+k) e assim por diante
                    fatorial[g] /= (j + g);
                }
            }
            for(unsigned int j = 0; j < n; j++){//Divide cada coeficiente pelo seu respectivo "fatorial"
                out[k]  [j] = a[j]*fatorial[0];
                out[k+1][j] = b[j]*fatorial[1];
                out[k+2][j] = c[j]*fatorial[2];
                out[k+3][j] = d[j]*fatorial[3];
            }
            out[0][0] = 0;
            for(unsigned int j = 0; j < n; j++){//Calcula os coeficientes de integração usando: Const_i+1 = F_i(x_i+1) + Const_i
                double delta = x[j+1] - x[j];
                out[0][j+1] = pow(delta, k)*(out[k][j] + delta*(out[k+1][j] + delta*(out[k+2][j] + delta*out[k+3][j]))) + out[0][j];
            }
        }
    }
};

class CubicSplineMonotonic {
private:
    // Pontos originais
    std::vector<double> x;   // nós
    std::vector<double> y;   // valores
    unsigned int n;
    // Coeficientes da spline em cada intervalo
    // S_i(x) = a_i + b_i dx + c_i dx² + d_i dx³
    std::vector<double> a, b, c, d;

public:
    CubicSplineMonotonic(const std::vector<double>& x_, const std::vector<double>& y_) : x(x_), y(y_){
        if (x.size() != y.size() || x.size() < 2) throw std::invalid_argument("Dados inválidos");

        n = x.size() - 1;
        a = y;
        b.resize(n);
        c.resize(n);
        d.resize(n);
        
        //Caso linear simples
        if(n == 1){
            b[0] = (y[1]-y[0])/(x[1]-x[0]);
            c[0] = 0;
            d[0] = 0;
            return;
        }

        std::vector<double> h(n);//Variação em x: x[i+1] - x[i]
        std::vector<double> delta(n);//derivada: (y[1]-y[0])/(x[1]-x[0])

        for(unsigned int i=0; i<n; i++){
            h[i] = x[i+1] - x[i];
            if(h[i] <= 0) throw std::runtime_error("x nao crescente");//A vaiação em x precisa ser positiva
            delta[i] = (y[i+1]-y[i]) / h[i];
        }

        std::vector<double> m(n+1);
        // extremo esquerdo
        m[0] = ((2*h[0] + h[1]) * delta[0] - h[0] * delta[1]) / (h[0] + h[1]);
        if(m[0]*delta[0] <= 0){
            m[0] = 0;
        }else if(((delta[0] < 0)!=(delta[1] < 0)) && (fabs(m[0]) > fabs(3*delta[0]))){
            m[0] = 3*delta[0];
        }

        // extremo direito
        m[n] = ((2*h[n-1] + h[n-2]) * delta[n-1] - h[n-1] * delta[n-2]) / (h[n-1] + h[n-2]);
        if(m[n]*delta[n-1] <= 0){
            m[n] = 0;
        }else if(((delta[n-1] < 0)!=(delta[n-2] < 0)) && (fabs(m[n]) > fabs(3*delta[n-1]))){
            m[n] = 3*delta[n-1];
        }

        // nós internos
        for(unsigned int i=1; i<n; i++){
            if(delta[i-1]*delta[i] <= 0){
                m[i] = 0;
            }else{
                double w1 = 2*h[i] + h[i-1];
                double w2 = h[i] + 2*h[i-1];
                m[i] = (w1 + w2) / (w1/delta[i-1] + w2/delta[i]);
            }
        }

        // coeficientes cúbicos
        for(unsigned int i=0;i<n;i++){
            b[i] = m[i];
            c[i] = (3*delta[i] -2*m[i] -m[i+1]) / h[i];
            d[i] = (m[i] + m[i+1] -2*delta[i]) / (h[i]*h[i]);
        }
    }

    double numericValue(double x_query, int k) const {

        if(k < -3) return 0.0;//Derivada de ordem maior que 3 é 0.

        // localizar intervalo
        unsigned int i = 0;

        if(x_query <= x[0]){
            i = 0;
        }else if(x_query >= x[n]){
            i = n-1;
        }else{
            unsigned int low = 0, high = n;
            while(high - low > 1){
                unsigned int mid = (low + high)/2;
                if(x[mid] <= x_query){
                    low = mid;
                }else{
                    high = mid;
                }
            }
            i = low;
        }

        double dx = x_query - x[i];

        // -------- CASO k = 0 --------
        switch(k){
        case 0:
            return a[i] + dx*(b[i] + dx*(c[i] + d[i]*dx));
        
        // -------- DERIVADAS --------
        case -1:
            return b[i] + dx*(2*c[i] + 3*d[i]*dx);
        case -2:
            return 2*c[i] + 6*d[i]*dx;
        case -3:
            return 6*d[i];

        // -------- INTEGRAIS --------
        default:
            std::vector<double> A, B, C, D, constIntegration;
            double fatorial[4] = {1,1,1,1};
            A.resize(i+1);
            B.resize(i+1);
            C.resize(i+1);
            D.resize(i+1);
            constIntegration.resize(n);
            for(uint8_t g = 0; g < 4; g++){
                for(unsigned int j = 1; j <= k; j++){//Calcula os fatoriais, para A é (0+1)*(0+2)...(0+k), para B é (1+1)*(1+2)...(1+k) e assim por diante
                    fatorial[g] *= (j + g);
                }
            }
            for(unsigned int j = 0; j <=i; j++){//Divide cada coeficiente pelo seu respectivo "fatorial"
                A[j] = a[j]/fatorial[0];
                B[j] = b[j]/fatorial[1];
                C[j] = c[j]/fatorial[2];
                D[j] = d[j]/fatorial[3];
            }
            constIntegration[0] = 0;
            for(unsigned int j = 0; j < i; j++){//Calcula os coeficientes de integração usando: Const_i+1 = F_i(x_i+1) + Const_i
                double delta = x[j+1] - x[j];
                constIntegration[j+1] = pow(delta, k)*(A[j] + delta*(B[j] + delta*(C[j] + delta*D[j]))) + constIntegration[j];
            }
            return pow(dx, k)*(A[i] + dx*(B[i] + dx*(C[i] + dx*D[i]))) + constIntegration[i];//Retorna o valor pedido.
        }
    }

    void Coeficients(std::vector<std::vector<double>>& out, const int k){//Vetor de saída: out0 + out1*x + out2*x²..., grau da integral (k<0 é derivada)
        if(k < -3){
            out.assign(1, std::vector<double>(1, 0.0));//Derivada menor que 3 é 0.0
            return;
        }

        out.assign(4+k, std::vector<double>(n+1, 0.0));//redimensiona out para 4+k X n+1

        // -------- CASO k = 0 --------
        switch(k){
        case 0:
            for(unsigned int j = 0; j < n; j++){
                out[0][j] = a[j];
                out[1][j] = b[j];
                out[2][j] = c[j];
                out[3][j] = d[j];
            }     
        break;   
        // -------- DERIVADAS --------
        case -1:
            for(unsigned int j = 0; j < n; j++){
                out[0][j] = b[j];
                out[1][j] = 2*c[j];
                out[2][j] = 3*d[j];
            }
        break;
        case -2:
            for(unsigned int j = 0; j < n; j++){
                out[0][j] = 2*c[j];
                out[1][j] = 6*d[j];
            }
        break;
        case -3:
            for(unsigned int j = 0; j < n; j++){
                out[0][j] = 6* d[j];
            }
        break;

        // -------- INTEGRAIS --------
        default:
            double fatorial[4] = {1,1,1,1};
            for(uint8_t g = 0; g < 4; g++){
                for(unsigned int j = 1; j <= k; j++){//Calcula os fatoriais, para A é (0+1)*(0+2)...(0+k), para B é (1+1)*(1+2)...(1+k) e assim por diante
                    fatorial[g] /= (j + g);
                }
            }
            for(unsigned int j = 0; j < n; j++){//Divide cada coeficiente pelo seu respectivo "fatorial"
                out[k]  [j] = a[j]*fatorial[0];
                out[k+1][j] = b[j]*fatorial[1];
                out[k+2][j] = c[j]*fatorial[2];
                out[k+3][j] = d[j]*fatorial[3];
            }
            out[0][0] = 0;
            for(unsigned int j = 0; j < n; j++){//Calcula os coeficientes de integração usando: Const_i+1 = F_i(x_i+1) + Const_i
                double delta = x[j+1] - x[j];
                out[0][j+1] = pow(delta, k)*(out[k][j] + delta*(out[k+1][j] + delta*(out[k+2][j] + delta*out[k+3][j]))) + out[0][j];
            }
        }
    }
};

#include <vector>
#include <cmath>
#include <stdexcept>

class CubicSplineInverse {

private:

    std::vector<double> x, y;
    unsigned int n;

    std::vector<double> a, b, c, d;

    std::vector<unsigned int> sectionIdx;
    unsigned int sectionCount = 0;

    static int sign(double v){ if(v>0) return 1; if(v<0) return -1; return 0; }

    unsigned int findSection(double yq) const {
        for(unsigned int s=0; s<sectionCount; s++){
            unsigned int i0=sectionIdx[s], i1=sectionIdx[s+1];
            if(y[i1]>y[i0]){
                if(yq>=y[i0] && yq<=y[i1]) return s;
            }else{
                if(yq<=y[i0] && yq>=y[i1]) return s;
            }
        }
        if(yq<=y.front()) return 0;
        return sectionCount-1;
    }

    unsigned int findInterval(double yq) const {

        unsigned int s=findSection(yq);
        unsigned int low=sectionIdx[s];
        unsigned int high=sectionIdx[s+1];

        bool asc=(y[high]>y[low]);

        while(high-low>1){
            unsigned int mid=(low+high)/2;

            if(asc){
                if(y[mid]<=yq) low=mid;
                else high=mid;
            }else{
                if(y[mid]>=yq) low=mid;
                else high=mid;
            }
        }

        return low;
    }

    static double risingFactorial(int g,int k){
        double r=1.0;
        for(int j=1;j<=k;j++) r*=(g+j);
        return r;
    }

public:

    CubicSplineInverse(const std::vector<double>& x_,const std::vector<double>& y_):x(x_),y(y_) {

        if(x.size()!=y.size() || x.size()<2) throw std::invalid_argument("Dados inválidos");

        n=y.size()-1;

        a=x;
        b.resize(n);
        c.resize(n);
        d.resize(n);

        sectionIdx.clear();
        sectionIdx.push_back(0);

        int lastSign=sign(y[1]-y[0]);

        for(unsigned int i=1;i<n;i++){
            double dy=y[i+1]-y[i];
            if(dy==0) throw std::runtime_error("y repetido");

            int s=sign(dy);

            if(s!=lastSign){
                sectionIdx.push_back(i);
                lastSign=s;
            }
        }

        sectionIdx.push_back(n);
        sectionCount=sectionIdx.size()-1;

        std::vector<double> h(n),delta(n);

        for(unsigned int i=0;i<n;i++){
            h[i]=y[i+1]-y[i];
            if(h[i]==0) throw std::runtime_error("y repetido");
            delta[i]=(x[i+1]-x[i])/h[i];
        }

        std::vector<double> m(n+1,0.0);

        for(unsigned int s=0;s<sectionCount;s++){

            unsigned int i0=sectionIdx[s];
            unsigned int i1=sectionIdx[s+1];

            unsigned int len=i1-i0;

            if(len==1){

                m[i0]=delta[i0];
                m[i1]=delta[i0];

                continue;
            }

            unsigned int i=i0;

            m[i]=((2*h[i]+h[i+1])*delta[i]-h[i]*delta[i+1])/(h[i]+h[i+1]);
            if(m[i]*delta[i]<=0) m[i]=0;

            for(i=i0+1;i<i1;i++){

                if(delta[i-1]*delta[i]<=0){
                    m[i]=0;
                }else{
                    double w1=2*h[i]+h[i-1];
                    double w2=h[i]+2*h[i-1];
                    m[i]=(w1+w2)/(w1/delta[i-1]+w2/delta[i]);
                }
            }

            i=i1;
            unsigned int im1=i-1;

            m[i]=((2*h[im1]+h[im1-1])*delta[im1]-h[im1]*delta[im1-1])/(h[im1]+h[im1-1]);
            if(m[i]*delta[im1]<=0) m[i]=0;
        }

        for(unsigned int i=0;i<n;i++){
            b[i]=m[i];
            c[i]=(3*delta[i]-2*m[i]-m[i+1])/h[i];
            d[i]=(m[i]+m[i+1]-2*delta[i])/(h[i]*h[i]);
        }
    }

    double numericValue(double yq,int k=0) const {

        if(k<-3) return 0.0;

        unsigned int i=findInterval(yq);
        double dy=yq-y[i];

        if(k==0 ) return a[i]+dy*(b[i]+dy*(c[i]+d[i]*dy));
        if(k==-1) return b[i]+dy*(2*c[i]+3*d[i]*dy);
        if(k==-2) return 2*c[i]+6*d[i]*dy;
        if(k==-3) return 6*d[i];

        double factorial[4];
        for(int g=0;g<4;g++) factorial[g]=risingFactorial(g,k);

        double sum=0.0;

        for(unsigned int j=0;j<i;j++){
            double t=y[j+1]-y[j];

            sum+= std::pow(t,k+0)*a[j]/factorial[0]
                + std::pow(t,k+1)*b[j]/factorial[1]
                + std::pow(t,k+2)*c[j]/factorial[2]
                + std::pow(t,k+3)*d[j]/factorial[3];
        }

        sum+= std::pow(dy,k+0)*a[i]/factorial[0]
            + std::pow(dy,k+1)*b[i]/factorial[1]
            + std::pow(dy,k+2)*c[i]/factorial[2]
            + std::pow(dy,k+3)*d[i]/factorial[3];

        return sum;
    }

};