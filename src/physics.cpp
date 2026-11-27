#include "physics.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

Simulation::Simulation(const Parameters& parameters):p(parameters) {
    if(!std::isfinite(p.width) || !std::isfinite(p.height) || !std::isfinite(p.radius) ||
       !std::isfinite(p.dt) || !std::isfinite(p.strength) || !std::isfinite(p.x0) ||
       !std::isfinite(p.y0) || !std::isfinite(p.sigmaX) || !std::isfinite(p.sigmaY) ||
       !std::isfinite(p.kx) || !std::isfinite(p.ky) || p.width<=0 || p.height<=0 ||
       p.intervals<32 || p.intervals>256 || p.count<1 || p.count>8 || p.dt<=0 ||
       p.sigmaX<=0 || p.sigmaY<=0)
        throw std::invalid_argument("Invalid simulation parameters");
    dx = p.width/p.intervals;
    dy = p.height/p.intervals;
    if(p.radius<2.5*std::max(dx,dy))
        throw std::invalid_argument("Gaussian width must be at least 2.5 spatial steps");
    int size = (p.intervals+1)*(p.intervals+1);
    potential.assign(size,0);
    psi.assign(size,0);
    phase.resize(size);
    line.resize(p.intervals-1);
    double factor = p.strength/(2*PI*p.radius*p.radius);
    for(int y=0;y<=p.intervals;++y) {
        for(int x=0;x<=p.intervals;++x) {
            double xx = coordinateX(x),yy = coordinateY(y);
            int j = index(x,y);
            for(int row=0;row<p.count;++row) {
                double centerY = -p.height/2+(row+1)*p.height/(p.count+1);
                for(int column=0;column<p.count;++column) {
                    double centerX = -p.width/2+(column+1)*p.width/(p.count+1);
                    double r2 = (xx-centerX)*(xx-centerX)+(yy-centerY)*(yy-centerY);
                    potential[j] += factor*std::exp(-r2/(2*p.radius*p.radius));
                }
            }
            phase[j] = std::exp(Complex(0,-p.dt*potential[j]/2));
            if(x>0 && x<p.intervals && y>0 && y<p.intervals) {
                double a = (xx-p.x0)/p.sigmaX,b = (yy-p.y0)/p.sigmaY;
                psi[j] = std::exp(-(a*a+b*b)/4)*std::exp(Complex(0,p.kx*xx+p.ky*yy));
            }
        }
    }
    normalize();
    prepare(dx,upperX,inverseX);
    prepare(dy,upperY,inverseY);
}

int Simulation::index(int x,int y) const {
    return y*(p.intervals+1)+x;
}

double Simulation::coordinateX(int x) const {
    return -p.width/2+x*dx;
}

double Simulation::coordinateY(int y) const {
    return -p.height/2+y*dy;
}

void Simulation::prepare(double spacing,std::vector<Complex>& upper,std::vector<Complex>& inverse) {
    int n = p.intervals-1;
    upper.resize(n);
    inverse.resize(n);
    Complex off(0,-p.dt/(4*spacing*spacing));
    Complex diagonal(1,p.dt/(2*spacing*spacing));
    for(int j=0;j<n;++j) {
        inverse[j] = 1.0/(diagonal-(j>0 ? off*upper[j-1] : Complex(0)));
        upper[j] = off*inverse[j];
    }
}

void Simulation::kinetic(bool alongX) {
    int n = p.intervals-1;
    double h = alongX ? dx : dy;
    const auto& upper = alongX ? upperX : upperY;
    const auto& inverse = alongX ? inverseX : inverseY;
    Complex off(0,-p.dt/(4*h*h));
    Complex diagonal(1,-p.dt/(2*h*h));
    int stride = alongX ? 1 : p.intervals+1;
    for(int fixed=1;fixed<p.intervals;++fixed) {
        int start = alongX ? index(1,fixed) : index(fixed,1);
        // Прямой ход прогонки: исходная строка ещё не перезаписана.
        for(int j=0;j<n;++j) {
            int k = start+j*stride;
            Complex right = diagonal*psi[k]-off*(psi[k-stride]+psi[k+stride]);
            line[j] = (right-(j>0 ? off*line[j-1] : Complex(0)))*inverse[j];
        }
        // Обратный ход прогонки восстанавливает новую строку или столбец.
        psi[start+(n-1)*stride] = line[n-1];
        for(int j=n-2;j>=0;--j) {
            int k = start+j*stride;
            psi[k] = line[j]-upper[j]*psi[k+stride];
        }
    }
}

void Simulation::step() {
    for(std::size_t j=0;j<psi.size();++j) psi[j] *= phase[j];
    kinetic(true);
    kinetic(false);
    for(std::size_t j=0;j<psi.size();++j) psi[j] *= phase[j];
    time += p.dt;
}

Diagnostics Simulation::measure() const {
    Diagnostics result;
    double area = dx*dy;
    for(int y=1;y<p.intervals;++y) {
        for(int x=1;x<p.intervals;++x) {
            int j = index(x,y);
            double rho = std::norm(psi[j]),weight = rho*area;
            result.norm += weight;
            result.x += coordinateX(x)*weight;
            result.y += coordinateY(y)*weight;
            result.left += weight*(2*x<p.intervals ? 1 : (2*x==p.intervals ? 0.5 : 0));
            result.bottom += weight*(2*y<p.intervals ? 1 : (2*y==p.intervals ? 0.5 : 0));
            result.maximum = std::max(result.maximum,rho);
            Complex hpsi = -(psi[j-1]-2.0*psi[j]+psi[j+1])/(2*dx*dx)
                -(psi[j-(p.intervals+1)]-2.0*psi[j]+psi[j+(p.intervals+1)])/(2*dy*dy)
                +potential[j]*psi[j];
            result.energy += std::real(std::conj(psi[j])*hpsi)*area;
        }
    }
    return result;
}

void Simulation::normalize() {
    double norm = 0;
    for(Complex value:psi) norm += std::norm(value)*dx*dy;
    if(!std::isfinite(norm) || norm<1e-100) throw std::invalid_argument("Initial packet is outside the well");
    for(auto& value:psi) value /= std::sqrt(norm);
}
