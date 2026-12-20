#define _USE_MATH_DEFINES
#include <iostream>
#include <cmath>
#include<vector>
#include<fstream>

using namespace std;

double mass = 0.0042;
double d = 0.0057;
double g = 9.81;
double As = M_PI * pow(d / 2, 2);
double Cd = 0.295;
double rho = 1.225;
double k = 0.5 * rho * As * Cd;
double v0 = 780;
double protectv = pow(M_E, -12);

int alphamil = 400;
double alpharad = alphamil * M_PI / 3200;

double vx0 = v0 * cos(alpharad);
double vy0 = v0 * sin(alpharad);

double dt = 0.0001;
double tEnd = 60.0;
int nSteps = trunc(tEnd / dt);

vector<vector<double>> arry(nSteps+1, std::vector<double>(4));

double x = 0;
double y = 0;

// 在 main 函数之前添加函数声明
vector<double> RK4fun(double t, const std::vector<double>& state, double dt, double k, double mass, double g);

template<typename T> T change(T a, T b)
{
	bool flag = false;
	do
	{
		cin >> b;
		if (b == 0)
		{
			flag = true;
		}
		else if (not(a == b) == true)
		{
			return b;
		}
		else
		{
			cout << "使用默认值" << endl;
			return a;
		}

	} while (flag);
	
}


int main()
{
	double m_cah = 0;
	double d_cah = 0;
	double g_cah = 0;
	double Cd_cah = 0;
	double rho_cah = 0;
	double v0_cah = 0;
	int alphamil_cah = 0;
	double dt_cah = 0.0000;
	double tEnd_cah = 0;
	arry[0] = { x, y, vx0, vy0 };

	cout << "请输入初速度（单位：m/s）：";
	v0 = change(v0, v0_cah);
	cout << "请输入发射角度（单位：mil）：";
	alphamil = change(alphamil, alphamil_cah);
	cout << "调整弹体质量（单位：kg）：";
	mass = change(mass, m_cah);
	cout << "调整弹体直径（单位：m）：";
	d = change(d, d_cah);
	cout << "调整空气阻力系数Cd的值（默认值为0.295）：";
	Cd = change(Cd, Cd_cah);
	cout << "修正空气密度rho的值（默认值为1.225）：";
	rho = change(rho, rho_cah);
	cout << "修正重力加速度g的值（默认值为9.81）：";
	g = change(g, g_cah);
	cout << "请输入时间步长（单位：s）：";
	dt = change(dt, dt_cah);
	cout << "请输入仿真总时间（单位：s）：";
	tEnd = change(tEnd, tEnd_cah);

	ofstream p;
	p.open("data.csv",ios::out|ios::trunc);
	for (int i = 0; i <= nSteps - 1; i++)
	{
		double t = i * dt;
		vector<double> state = arry[i];// state: [x, y, vx, vy]
		arry[i + 1] = RK4fun(t, state,dt,k,mass,g);
		if (arry[i+1][3]<=0 && arry[i+1][1]<=0)
		{
			double y0 = arry[i][1];
			double y1 = arry[i + 1][1];
			double xs = arry[i][0];
			double x1 = arry[i + 1][0];
			double frac = -y0 / (y1 - y0);
			arry[i + 1][0] = xs + frac * (x1 - xs);
			arry[i + 1][1] = 0;
			p << arry[i + 1][0] << "," << arry[i + 1][1] << "," << arry[i + 1][2] << "," << arry[i + 1][3] << endl;
			break;
		}
		p << arry[i + 1][0] << "," << arry[i + 1][1] << "," << arry[i + 1][2] << "," << arry[i + 1][3] << endl;
	}
	p.close();
	return 0;
}


// RK4fun函数定义
vector<double> RK4fun(double t, const std::vector<double>& state, double dt, double k, double mass, double g)
{
	// state: [x, y, vx, vy]
	double x = state[0];
	double y = state[1];
	double vx = state[2];
	double vy = state[3];

	auto f = [&](double x, double y, double vx, double vy) -> std::vector<double> {
		double v = max(sqrt(vx * vx + vy * vy),protectv);
		double ax = -k / mass * v * vx;
		double ay = -g - k / mass * v * vy;
		return { vx, vy, ax, ay };
		};

	std::vector<double> k1 = f(x, y, vx, vy);
	std::vector<double> k2 = f(x + 0.5 * dt * k1[0], y + 0.5 * dt * k1[1], vx + 0.5 * dt * k1[2], vy + 0.5 * dt * k1[3]);
	std::vector<double> k3 = f(x + 0.5 * dt * k2[0], y + 0.5 * dt * k2[1], vx + 0.5 * dt * k2[2], vy + 0.5 * dt * k2[3]);
	std::vector<double> k4 = f(x + dt * k3[0], y + dt * k3[1], vx + dt * k3[2], vy + dt * k3[3]);

	std::vector<double> next_state(4);
	for (int i = 0; i < 4; ++i)
	{
		next_state[i] = state[i] + dt / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
	}
	return next_state;
}