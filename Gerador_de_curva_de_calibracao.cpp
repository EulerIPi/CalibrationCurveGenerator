#include <iostream>
#include <fstream>
#include <vector>
#include <iomanip>  // std::setprecision
#include <limits>
#include "SplineCubic.cpp"

bool monoton = true;
double passo, term1, term2;
void createArquive(const std::vector<double>& x, const std::vector<double>& y, std::string nomeArquivo, std::string typeVar){
    if (x.size() != y.size()) throw std::runtime_error("Vetores x e y com tamanhos diferentes.");
    std::string nameFunction = nomeArquivo;
    if (nomeArquivo.size() < 2 || nomeArquivo.substr(nomeArquivo.size()-2) != ".h") nomeArquivo += ".h";
    
    std::ofstream arquivo(nomeArquivo);

    if (!arquivo.is_open()) throw std::runtime_error("Erro ao abrir o arquivo.");

    size_t N = x.size();

    // Configura precisão numérica
    arquivo << std::setprecision(15);

    // Gera include guard automático
    std::string guard = nomeArquivo;
    for (char& c : guard) {
        if (std::isalnum(static_cast<unsigned char>(c))){
            c = std::toupper(c);
        }else{
            c = '_';
        }
    }
    guard += "_INCLUDED";

    arquivo << "#ifndef " << guard << "\n";
    arquivo << "#define " << guard << "\n";
    arquivo << "const " << typeVar <<" passo_"<< nameFunction <<" = " << passo << ", inicio_"<< nameFunction << " = " << term1 << ";" << "\n"; 
    if(monoton){
        arquivo << "const " << typeVar << " invPass_" << nameFunction << " = 1.0"; if(typeVar == "float"){arquivo << "f";} arquivo << "/"; if(typeVar == "float"){arquivo << float(passo); if(std::floor(passo) == passo) arquivo << ".0"; arquivo << "f";}else{arquivo << passo;} arquivo << ";" << "\n";
        arquivo << "const " << typeVar << " " << nameFunction << "Array[" << N << "] = {";
        // Segunda linha (y)
        for (size_t i = 0; i < N; ++i) {
            arquivo << y[i];
            if(typeVar == "float"){
                if(std::floor(y[i]) == y[i]) arquivo << ".0";
                arquivo << "f";
            }
            if (i != N - 1) arquivo << ", ";
        }
        arquivo << "};\n";

        arquivo << typeVar << " " << nameFunction << "("<< typeVar <<" val_"<< nameFunction <<"){\n";
        arquivo << "    if(val_"  << nameFunction << " <= inicio_" << nameFunction << ") return " << nameFunction << "Array[0];"<<"\n";
        arquivo << "    if(val_"  << nameFunction << " >= inicio_" << nameFunction << " + " << N-1 << "*passo_" << nameFunction << ") return " << nameFunction << "Array[" << N-1 << "];" << "\n";
        arquivo << "    " << typeVar << " point_" << nameFunction << " = (val_" << nameFunction << " - inicio_" << nameFunction << ")*invPass_" << nameFunction << ";" << "\n";
        arquivo << "    unsigned int floorVal_" << nameFunction << " = (unsigned int)point_" << nameFunction << ";" << "\n";
        //arquivo << "    return "<< nameFunction <<"Array[floorVal_"<< nameFunction <<"] + (val_"<< nameFunction <<" - (inicio_"<< nameFunction <<" + floorVal_"<< nameFunction <<" * passo_"<< nameFunction <<"))*("<< nameFunction <<"Array[floorVal_"<< nameFunction <<"+1] - "<< nameFunction <<"Array[floorVal_"<< nameFunction <<"])/passo_"<< nameFunction <<";"<<"\n";
        arquivo << "    return (" << nameFunction << "Array[floorVal_" << nameFunction << " +1] - " << nameFunction << "Array[floorVal_" << nameFunction << "]) * (point_" << nameFunction << " - floorVal_" << nameFunction << ") + " << nameFunction << "Array[floorVal_" << nameFunction << "];\n";
    }else{
        arquivo << "const " << typeVar << " "     << nameFunction <<"Array[2][" << N << "] = {";
        // Primeira linha (x)
        arquivo << "    {";
        for (size_t i = 0; i < N; ++i) {
            arquivo << x[i];
            if(typeVar == "float"){
                if(std::floor(x[i]) == x[i]) arquivo << ".0";
                arquivo << "f";
            }
            if (i != N - 1) arquivo << ", ";
        }
        arquivo << "},\n";

        // Segunda linha (y)
        arquivo << "    {";
        for (size_t i = 0; i < N; ++i) {
            arquivo << y[i];
            if(typeVar == "float"){
                if(std::floor(y[i]) == y[i]) arquivo << ".0";
                arquivo << "f";
            }
            if (i != N - 1) arquivo << ", ";
        }
        arquivo << "}\n";

        arquivo << "};\n";

        arquivo << typeVar << " " << nameFunction << "("<< typeVar <<" val){\n";
        arquivo << "    for(int i = 0; i < " << N -1 << "; i++){\n";
        arquivo << "        if("<< nameFunction <<"Array[1][i] <= val && val <= "<< nameFunction <<"Array[1][i+1]){\n";
        arquivo << "            return "<< nameFunction <<"Array[0][i] + (val - "<< nameFunction <<"Array[1][i])*("<< nameFunction <<"Array[0][i+1] - "<< nameFunction <<"Array[0][i])/("<< nameFunction <<"Array[1][i+1] - "<< nameFunction <<"Array[1][i]);\n";
        arquivo << "        }\n";
        arquivo << "    }\n";
        arquivo << "    if(val < "<< nameFunction <<"Array[1][0]) return "<< nameFunction <<"Array[1][0];\n";
        arquivo << "    return "<< nameFunction <<"Array[1][" << N - 1 << "];\n";
    }
    arquivo << "}\n";
    arquivo << "#endif";
    arquivo.close();
}


int main(){
    std::vector<double> esp;
    std::vector<double> ret;

    std::string nomeArquivo;
    double esperado, retornado;

    std::cout << "Digite o nome da curva: ";
    std::cin >> nomeArquivo;
    char charTypeVar;

    floatDouble:
    std::cout << "Digite F for float or D for double:";
    std::cin >> charTypeVar;
    std::string typeVar;
    if(charTypeVar == 'd' || charTypeVar == 'D'){
        typeVar = "double";
    }else if(charTypeVar == 'f' || charTypeVar == 'F'){
        typeVar = "float";
    }else{
        std::cout << "invalid option.\n";
        std::cin.clear(); // limpa o failbit
        std::cin.ignore(std::numeric_limits<std::streamsize>::max(), '\n'); // clear buffer
        goto floatDouble;
    }

    static bool derivate_signal, derivate_signal_ant;
    double esperado_ant, retornado_ant;
    bool firstLoop1 = true, firstLoop2 = true;
    while(true){
        std::cout << "\nDigite o valor esperado e o retornado separados por espaco (para sair digite valores nao numericos):\n";
        if(!(std::cin >> esperado >> retornado)){
            std::cin.clear(); // clear o failbit
            std::cin.ignore(std::numeric_limits<std::streamsize>::max(), '\n'); // clear buffer
            break;
        }
        if(firstLoop1){
            esperado_ant = esperado;
            retornado_ant = retornado;
            firstLoop1 = false;
        }else{
            double dx = esperado - esperado_ant;
            double dy = retornado - retornado_ant;
            if(dx != 0 && dy != 0) derivate_signal = (dy > 0) == (dx > 0);//calculates the signal of the derivate, if it is 0 or 1/0 maintains the old value
            if(firstLoop2){
                derivate_signal_ant = derivate_signal;
                firstLoop2 = false;
            }else if(derivate_signal != derivate_signal_ant){
                monoton = false;
                derivate_signal_ant = derivate_signal;
            }
        }
        std::cout << "monoton:" << monoton;
        esperado_ant = esperado;
        retornado_ant = retornado;
        esp.push_back(esperado);
        ret.push_back(retornado);
    }
    CubicSpline spline = monoton ? CubicSpline(ret, esp) : CubicSpline(esp, ret);

    unsigned int quantPoints;
    //std::cout << "Digite a quantidade de pontos, o passo e o primeiro termo da curva separados por espaco:\n";
    //std::cin >> quantPoints >> passo >> term1;
    while(true){
        std::cout << "Digite o primeiro e o ultimo termo e a quntidade de pontos da curva separados por espaco:\n";
        if(std::cin >> term1 >> term2 >> quantPoints && term1 < term2) break;
        std::cin.clear(); // limpa o failbit
        std::cin.ignore(std::numeric_limits<std::streamsize>::max(), '\n'); // limpa buffer
    }
    passo = (term2 - term1)/(quantPoints-1);
    std::vector<double> x(quantPoints), y(quantPoints);
    for(unsigned int i = 0; i < quantPoints; i++){
        x[i] = i*passo + term1;
        y[i] = spline.numericValue(x[i], 0);
    }
    createArquive(x, y, nomeArquivo, typeVar);
    return 0;
}