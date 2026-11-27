#pragma once
#include <complex>
#include <vector>

using Complex = std::complex<double>;
constexpr double PI = 3.14159265358979323846;

struct Parameters {
    double width = 8;
    double height = 6;
    int intervals = 128;
    int count = 3;              // N: число гауссианов по каждой оси.
    double strength = 1;       // Интеграл одного двумерного гауссиана по плоскости.
    double radius = 0.2;       // Стандартное отклонение одного купола по каждой оси.
    double dt = 0.001;
    double x0 = -2.4;
    double y0 = -0.6;
    double sigmaX = 0.45;
    double sigmaY = 0.45;
    double kx = 3;
    double ky = 0.8;
};

struct Diagnostics {
    double norm = 0;
    double energy = 0;
    double x = 0;
    double y = 0;
    double left = 0;
    double bottom = 0;
    double maximum = 0;
};

// Двумерная модель с нулевой функцией на внешних стенках.
class Simulation {
public:
    Parameters p;
    double dx = 0,dy = 0,time = 0;
    std::vector<double> potential;
    std::vector<Complex> psi;
    // Строит сетку, решётку потенциалов и нормированный гауссов пакет.
    explicit Simulation(const Parameters& parameters = Parameters());
    // Переводит двумерный номер узла в номер элемента одномерного массива.
    int index(int x,int y) const;
    // Возвращает координаты узла в безразмерных единицах.
    double coordinateX(int x) const;
    double coordinateY(int y) const;
    // Выполняет симметричное расщепление V/2,Tx,Ty,V/2 с неявной прогонкой.
    void step();
    // Считает полную вероятность, энергию, средние координаты и вероятности половин.
    Diagnostics measure() const;
    // Нормирует явно заданное начальное состояние (не используется внутри step).
    void normalize();
private:
    std::vector<Complex> phase,upperX,inverseX,upperY,inverseY,line;
    // Подготавливает постоянные коэффициенты прогонки для кинетического шага.
    void prepare(double spacing,std::vector<Complex>& upper,std::vector<Complex>& inverse);
    // Выполняет неявную кинетическую эволюцию каждой строки или столбца.
    void kinetic(bool alongX);
};
