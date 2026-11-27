#include "physics.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

// Останавливает проверку при нарушении физического или численного свойства.
void require(bool condition,const char* description) {
    if(!condition) throw std::runtime_error(description);
}

// Проверяет точные нулевые значения волновой функции на четырёх стенках.
void checkWalls(const Simulation& sim) {
    int n = sim.p.intervals;
    for(int j=0;j<=n;++j) {
        require(sim.psi[sim.index(j,0)]==Complex(0),"Bottom wall");
        require(sim.psi[sim.index(j,n)]==Complex(0),"Top wall");
        require(sim.psi[sim.index(0,j)]==Complex(0),"Left wall");
        require(sim.psi[sim.index(n,j)]==Complex(0),"Right wall");
    }
}

// Считает относительную сеточную разность двух состояний, включая комплексную фазу.
double difference(const Simulation& a,const Simulation& b) {
    double result = 0;
    for(std::size_t j=0;j<a.psi.size();++j) result += std::norm(a.psi[j]-b.psi[j])*a.dx*a.dy;
    return std::sqrt(result);
}

// Проверяет сохранение плотности собственного состояния пустой прямоугольной ямы.
void stationaryTest() {
    Parameters p;
    p.strength = 0; p.intervals = 64; p.radius = 0.4;
    Simulation sim(p);
    for(int y=0;y<=p.intervals;++y) for(int x=0;x<=p.intervals;++x) {
        sim.psi[sim.index(x,y)] = (x==0 || y==0 || x==p.intervals || y==p.intervals) ? 0 :
            std::sin(2*PI*x/p.intervals)*std::sin(3*PI*y/p.intervals);
    }
    sim.normalize();
    auto initial = sim.psi;
    double e0 = sim.measure().energy;
    double discrete = (1-std::cos(2*PI/p.intervals))/(sim.dx*sim.dx)
        +(1-std::cos(3*PI/p.intervals))/(sim.dy*sim.dy);
    require(std::abs(e0-discrete)<1e-11,"Discrete rectangular well eigenvalue");
    double ex = (1-std::cos(2*PI/p.intervals))/(sim.dx*sim.dx);
    double ey = (1-std::cos(3*PI/p.intervals))/(sim.dy*sim.dy);
    for(int j=0;j<1500;++j) sim.step();
    Complex exactPhase = std::exp(Complex(0,-sim.time*2/p.dt*(std::atan(p.dt*ex/2)+std::atan(p.dt*ey/2))));
    double error = 0;
    for(std::size_t j=0;j<sim.psi.size();++j) error = std::max(error,std::abs(sim.psi[j]-initial[j]*exactPhase));
    require(error<1e-11,"Separable time evolution and phase");
    auto m = sim.measure();
    require(std::abs(m.norm-1)<1e-11,"Stationary norm");
    require(std::abs(m.energy-e0)<1e-10,"Free well energy conservation");
    checkWalls(sim);
}

// Проверяет знак, симметрию и нормировку двумерных гауссовых потенциалов.
void potentialTest() {
    Parameters p;
    p.intervals = 128; p.count = 2; p.radius = 0.2;
    Simulation sim(p);
    double integral = 0;
    for(int y=1;y<p.intervals;++y) for(int x=1;x<p.intervals;++x) {
        int j = sim.index(x,y);
        integral += sim.potential[j]*sim.dx*sim.dy;
        require(std::abs(sim.potential[j]-sim.potential[sim.index(p.intervals-x,y)])<1e-12,"X symmetry");
        require(std::abs(sim.potential[j]-sim.potential[sim.index(x,p.intervals-y)])<1e-12,"Y symmetry");
    }
    require(std::abs(integral-4*p.strength)<1e-8,"Integral of four well-separated Gaussians");
    p.strength = -p.strength;
    Simulation negative(p);
    for(std::size_t j=0;j<sim.potential.size();++j)
        require(std::abs(sim.potential[j]+negative.potential[j])<1e-14,"Potential sign reversal");
}

// Проверяет порядок по времени и уменьшение ошибки энергии при уточнении шага.
void splittingTest(double strength) {
    Parameters p;
    p.intervals = 64; p.radius = 0.4; p.count = 2; p.strength = strength; p.dt = 0.004;
    Simulation coarse(p);
    p.dt = 0.002; Simulation medium(p);
    p.dt = 0.001; Simulation fine(p);
    double initialEnergy = coarse.measure().energy;
    for(int j=0;j<200;++j) coarse.step();
    for(int j=0;j<400;++j) medium.step();
    for(int j=0;j<800;++j) fine.step();
    double a = difference(coarse,medium),b = difference(medium,fine);
    require(a>3.7*b && a<4.3*b,"Second-order time convergence");
    double energyCoarse = std::abs(coarse.measure().energy-initialEnergy);
    double energyMedium = std::abs(medium.measure().energy-initialEnergy);
    require(energyMedium<0.3*energyCoarse,"Energy error decreases with dt");
    require(std::abs(fine.measure().norm-1)<1e-11,"Split evolution norm conservation");
    checkWalls(fine);
    std::cout << "g=" << strength << ": convergence ratio=" << a/b
        << ", energy error=" << energyCoarse << " -> " << energyMedium << '\n';
}

// Проверяет направление движения центра пакета при отсутствии центральных потенциалов.
void motionTest() {
    Parameters p;
    p.intervals = 96; p.radius = 0.25; p.strength = 0;
    p.x0 = -1; p.y0 = -0.5; p.kx = 2; p.ky = -1;
    Simulation sim(p);
    auto before = sim.measure();
    for(int j=0;j<100;++j) sim.step();
    auto after = sim.measure();
    require(after.x>before.x+0.17 && after.x<before.x+0.22,"Packet moves toward positive X");
    require(after.y<before.y-0.08 && after.y>before.y-0.12,"Packet moves toward negative Y");
    require(std::abs(after.energy-before.energy)<1e-10,"Free packet energy conservation");
}

// Запускает проверки модели без окна, raylib и raygui.
int main() {
    try {
        stationaryTest();
        potentialTest();
        splittingTest(1);
        splittingTest(-1);
        motionTest();
        bool rejected = false;
        try {Parameters p; p.radius = 0.001; Simulation unresolved(p);} catch(const std::invalid_argument&) {rejected = true;}
        require(rejected,"Reject unresolved Gaussian");
        std::cout << "All 2D physical checks passed.\n";
    } catch(const std::exception& error) {
        std::cerr << "FAILED: " << error.what() << '\n';
        return 1;
    }
}
