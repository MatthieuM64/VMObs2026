/*C++ CODE - MANGEAT MATTHIEU - 2022*/
/*TWO SPECIES VICSEK MODEL*/

//////////////////////
///// LIBRAIRIES /////
//////////////////////

//Public librairies
#include <cstdlib>
#include <stdlib.h>
#include <cmath>
#include <algorithm>
#include <vector>
#include <map>
#include <string>
#include <string.h>
#include <ctime>
#include <iostream>
#include <fstream>
#include <sstream>
#include <omp.h>

using namespace std;

//Personal libraries
#include "lib/random_OMP.cpp"
#include "lib/special_functions.cpp"

//Give back an angle in [-Pi,Pi].
void mod_angle(double &theta)
{
	while (theta <= -M_PI) theta += 2*M_PI;
	while (theta > M_PI) theta -= 2*M_PI;
}

///////////////////////////////
///// OPENMP VECTOR CLASS /////
///////////////////////////////

template <typename T>
class omp_vector : public vector<T>
{
	private:
	
	omp_lock_t lock;
	
	public:
	
	omp_vector();
	void atomic_push_back(const T &p);
};

template <typename T>
omp_vector<T>::omp_vector()
{
	omp_init_lock(&lock);
}

template <typename T>
void omp_vector<T>::atomic_push_back(const T &p)
{
	omp_set_lock(&lock);
	vector<T>::push_back(p);
	omp_unset_lock(&lock);
}

//////////////////////////
///// PARTICLE CLASS /////
//////////////////////////

class particle
{
	public:
	
	double x,y; //Position of the particle.
	double dx, dy; //Displacement of the particle.
	double theta, ctheta, stheta; //Orientation of the particle.
	double MX_avg, MY_avg; //Average orientation in the neighborhood.
	int species; //Species = 0 or 1

	particle(const int &LX, const int &LY, const double &R2, const int &species0, const int &init); //Initial position and orientation.
	int band_formation(const double &x0, const double &alpha, const double &kappa, const int &LX);
	void update_orientation_angular_noise(const double &eta); //Update orientation with angular noise.
	void update_orientation_vectorial_noise(const double &eta); //Update orientation with vectorial noise.
	double collision_time(const double &v0, const double &R2, const int &LX, const int &LY); //collision time
	void update_position(const double &v0, const int &LX, const int &LY, const double &R2, const double &alpha); //Update position.
};

//Creation of bands
int particle::band_formation(const double &x0, const double &alpha, const double &kappa, const int &LX)
{
	const double r=ran();
	double XX=0.;
	if (r<kappa)
	{
		XX=x0+alpha*r/kappa;
		XX-=floor(XX);
	}
	else
	{
		XX=x0+(1-alpha)*(r-kappa)/(1-kappa)+alpha;
		XX-=floor(XX);
		theta=-M_PI+2*M_PI*ran(); //Gaseous phase -> change the spin to random.
	}
	return int(XX*LX);
}

particle::particle(const int &LX, const int &LY, const double &R2, const int &species0, const int &init)
{
	static const double alpha=0.125, kappa=0.8;
	
	//Spin of the particle.
	species=species0;
	
	//Displacement.
	dx=0.;
	dy=0.;
	
	if (init==0) //APF state.
	{
		do
		{
			theta=M_PI*species;
			//x=0.5*LX*(1-species)+LX*ran()/8;
			x=band_formation(0.5*species,alpha,kappa,LX);
			y=LY*ran();
		}while(square(x-0.5*LX)+square(y-0.5*LY)<R2);
	}
	else if (init==1) //PF state.
	{
		do
		{
			theta=0;
			x=band_formation(0.5*species,alpha,kappa,LX);
			//x=0.5*LX*(1-species)+LX*ran()/8;
			y=LY*ran();
		}while(square(x-0.5*LX)+square(y-0.5*LY)<R2);
	}
	else if (init==2) //Chiral orientation.
	{
		theta=M_PI/2.*species;
		do
		{
			x=LX*ran();
			y=LY*ran();
		}while(square(x-0.5*LX)+square(y-0.5*LY)<R2);
	}
	else if (init==3) //Disordered configuration.
	{
		theta=-M_PI+2*M_PI*ran();
		do
		{
			x=LX*ran();
			y=LY*ran();
		}while(square(x-0.5*LX)+square(y-0.5*LY)<R2);
	}
	else if (init==4) //Ordered configuration (PF).
	{
		theta=0;
		do
		{
			x=LX*ran();
			y=LY*ran();
		}while(square(x-0.5*LX)+square(y-0.5*LY)<R2);
	}
	else if (init==5) //Ordered configuration (APF).
	{
		theta=species*M_PI;
		do
		{
			x=LX*ran();
			y=LY*ran();
		}while(square(x-0.5*LX)+square(y-0.5*LY)<R2);
	}
	else
	{
		cerr << "BAD INIT VALUE: " << init << endl;
		abort();
	}
	
	ctheta=cos(theta);
	stheta=sin(theta);
}

//Update orientation with angular noise.
void particle::update_orientation_angular_noise(const double &eta)
{
	theta = atan2(MY_avg,MX_avg) + 2*M_PI*eta*(ran()-0.5);
	mod_angle(theta);
	
	ctheta=cos(theta);
	stheta=sin(theta);
}

//Update orientation.
void particle::update_orientation_vectorial_noise(const double &eta)
{
	const double phi=2*M_PI*ran();
	const double vx=MX_avg+eta*cos(phi);
	const double vy=MY_avg+eta*sin(phi);
	theta=atan2(vy,vx);
	
	ctheta=cos(theta);
	stheta=sin(theta);
}


//Collision time
double particle::collision_time(const double &v0, const double &R2, const int &LX, const int &LY)
{
	const double X=x-0.5*LX, Y=y-0.5*LY;
	const double s=X*ctheta+Y*stheta, disc=s*s+R2-X*X-Y*Y;
	
	if (disc>0)
	{
		const double tc=-(s+sqrt(disc))/v0;
		if (tc>0 and tc<1)
		{
			return tc;
		}
	}
	return 1;
}

//Update position.
void particle::update_position(const double &v0, const int &LX, const int &LY, const double &R2, const double &alpha)
{
	const double tc=collision_time(v0,R2,LX,LY);
	
	if (tc<1)
	{
		//Update the displacement.
		dx += v0*tc*ctheta;
		dy += v0*tc*stheta;
		
		//Update the position.
		x += v0*tc*ctheta;
		y += v0*tc*stheta;
		
		double theta_ref=M_PI-theta+2*atan2(y-0.5*LY,x-0.5*LX);
		mod_angle(theta_ref);
		
		double dtheta=theta_ref-theta;
		mod_angle(dtheta);
		
		theta=theta+alpha*dtheta;
		mod_angle(theta);
		
		ctheta=cos(theta);
		stheta=sin(theta);
		
		const double ctheta_ref=cos(theta_ref), stheta_ref=sin(theta_ref);
		
		//Update the displacement.
		dx += v0*(1-tc)*ctheta_ref;
		dy += v0*(1-tc)*stheta_ref;
		
		//Update the position.
		x += v0*(1-tc)*ctheta_ref;
		y += v0*(1-tc)*stheta_ref;
	}
	else
	{
		//Update the displacement.
		dx += v0*ctheta;
		dy += v0*stheta;
	
		//Update the position.
		x += v0*ctheta;
		y += v0*stheta;
	}
	
	if (x>=LX) x-=LX;
	else if (x<0) x+=LX;
		
	if (y>=LY) y-=LY;
	else if (y<0) y+=LY;
}

///////////////////////////
///// BASIC FUNCTIONS /////
///////////////////////////

//Distance between two particles in periodic space.
double distance(const particle &part1, const particle &part2, const int &LX, const int &LY)
{
	const double DX=fabs(part1.x-part2.x);
	const double DY=fabs(part1.y-part2.y);	
	return square(min(DX,LX-DX)) + square(min(DY,LY-DY));
}

//Order parameter VS.
vector<double> VS(const int &Npart, const vector<particle> &PART)
{
	vector<double> vs(2,0.);
	for (int i=0; i<Npart; i++)
	{
		vs[0]+=PART[i].ctheta;
		vs[1]+=PART[i].stheta;
	}
	vs[0]/=Npart;
	vs[1]/=Npart;
	return vs;	
}

//Order parameter VA.
vector<double> VA(const int &Npart, const vector<particle> &PART)
{
	vector<double> va(2,0.);
	for (int i=0; i<Npart; i++)
	{
		const int spin=1-2*PART[i].species;
		va[0]+=spin*PART[i].ctheta;
		va[1]+=spin*PART[i].stheta;
	}
	va[0]/=Npart;
	va[1]/=Npart;
	return va;	
}


//mean orientation of S species
double THETAS(const int &Npart, const vector<particle> &PART, const int &s)
{
	vector<double> mag(2,0.);
	for (int i=0; i<Npart; i++)
	{
		if (PART[i].species==s)
		{
			mag[0]+=PART[i].ctheta;
			mag[1]+=PART[i].stheta;
		}
	}
	return atan2(mag[1],mag[0]);
}

//Mean-square displacement.
vector<double> MSD(const int &Npart, const vector<particle> &PART)
{
	double DX=0, DY=0;
	double DX2=0., DY2=0.;
	for (int i=0; i<Npart; i++)
	{
		DX+=PART[i].dx/Npart;
		DX2+=PART[i].dx*PART[i].dx/Npart;
		DY+=PART[i].dy/Npart;
		DY2+=PART[i].dy*PART[i].dy/Npart;
	}	
	vector<double> DR(2,0.);
	DR[0]=DX2+DY2;
	DR[1]=DX*DX+DY*DY;
	return DR;
}

//Average angle near each particles at time t.
void THETA_AVG(const int &LX, const int &LY, const int &Npart, vector<particle> &PART)
{
	//Create a matrix with particle locations, box[i][j] regroups the particle indices with i<x<i+1 and j<y<j+1.
	vector< omp_vector<int> > box(LX*LY);
	
	#pragma omp parallel for default(shared) schedule(static)
	for (int i=0; i<Npart; i++)
	{
		box[int(PART[i].x)*LY+int(PART[i].y)].atomic_push_back(i);
	}
	
	#pragma omp parallel for default(shared) schedule(static)
	for (int k=0; k<LX*LY; k++)
	{
		sort(box[k].begin(), box[k].end());
	}
	
	//Calculate the average angle of neighbours.
	#pragma omp parallel for default(shared) schedule(static)
	for (int i=0; i<Npart; i++)
	{
		const int X0=int(PART[i].x), Y0=int(PART[i].y);
		
		//Take the average magnetisation for particles in neighbour boxes and with a distance smaller than 1.
		const int xm=X0-1+(X0==0)*LX, xp=X0+1-(X0==LX-1)*LX;
		const int ym=Y0-1+(Y0==0)*LY, yp=Y0+1-(Y0==LY-1)*LY;
		int NN[9]={xm*LY + ym, xm*LY + Y0, xm*LY + yp, X0*LY + ym, X0*LY + Y0, X0*LY + yp, xp*LY + ym, xp*LY + Y0, xp*LY + yp};
		
		int n_neigh=0;
		double MX=0., MY=0.;		
		for (int k:NN)
		{
			const omp_vector<int> &neighbours=box[k];
			for (int j:neighbours)
			{
				if (distance(PART[i],PART[j],LX,LY)<1)
				{
					MX+=PART[j].ctheta;
					MY+=PART[j].stheta;
					n_neigh++;
				}
			}
		}
		if (n_neigh==0) abort();
		PART[i].MX_avg=MX/n_neigh;
		PART[i].MY_avg=MY/n_neigh;
	}
}

//Export densities and mean orientations in a file.
void exportDensity(const double &v0, const double &eta, const double &rho0, const double &Robs, const double &alpha, const int &LX, const int &LY, const double &t, const int &init, const int &RAN, const int &Npart, const vector<particle> &PART)
{
	const int Nsites=LX*LY;
	
	//Local density of each species.
	vector<int> rhoA(Nsites,0), rhoB(Nsites,0);
	vector<double> mAx(Nsites,0.), mAy(Nsites,0.), mBx(Nsites,0.), mBy(Nsites,0.);
	
	for (int i=0; i<Npart; i++)
	{
		if (PART[i].species==0)
		{
			rhoA[int(PART[i].y)*LX+int(PART[i].x)]++;
			mAx[int(PART[i].y)*LX+int(PART[i].x)]+=PART[i].ctheta;
			mAy[int(PART[i].y)*LX+int(PART[i].x)]+=PART[i].stheta;
		}
		else
		{
			rhoB[int(PART[i].y)*LX+int(PART[i].x)]++;
			mBx[int(PART[i].y)*LX+int(PART[i].x)]+=PART[i].ctheta;
			mBy[int(PART[i].y)*LX+int(PART[i].x)]+=PART[i].stheta;
		}
	}
	
	
	vector<int16_t> rho(Nsites,0);
	vector<float> thetaA(Nsites,0), thetaB(Nsites,0);
	
	for (int i=0;i<Nsites;i++)
	{
		if (rhoA[i]>rhoB[i] or (rhoA[i]==rhoB[i] and ran_hash()<0.5))
		{
			rho[i]=rhoA[i];
		}
		else
		{
			rho[i]=-rhoB[i];
		}
		if (rhoA[i]==0)
		{
			thetaA[i]=NAN;
		}
		else
		{
			thetaA[i]=atan2(mAy[i],mAx[i]);
		}
		if (rhoB[i]==0)
		{
			thetaB[i]=NAN;
		}
		else
		{
			thetaB[i]=atan2(mBy[i],mBx[i]);
		}
	}
	
	//Creation of the file.
	static const int dossier=system("mkdir -p ./data_VM_dynamics/");
	
	stringstream ssDensity;
	ssDensity << "./data_VM_dynamics/VM_rho_v0=" << v0 << "_eta=" << eta << "_rho0=" << rho0 << "_R=" << Robs << "_alpha=" << alpha << "_LX=" << LX << "_LY=" << LY << "_init=" << init << "_ran=" << RAN << "_t=" << t << ".bin";
	string nameDensity = ssDensity.str();
	ofstream fileDensity(nameDensity.c_str(),ios::binary);
	fileDensity.write(reinterpret_cast<const char*>(rho.data()), Nsites*sizeof(int16_t));
	fileDensity.close();
	
	stringstream ssThetaA;
	ssThetaA << "./data_VM_dynamics/VM_thetaA_v0=" << v0 << "_eta=" << eta << "_rho0=" << rho0 << "_R=" << Robs << "_alpha=" << alpha << "_LX=" << LX << "_LY=" << LY << "_init=" << init << "_ran=" << RAN << "_t=" << t << ".bin";
	string nameThetaA = ssThetaA.str();
	ofstream fileThetaA(nameThetaA.c_str(),ios::binary);
	fileThetaA.write(reinterpret_cast<const char*>(thetaA.data()), Nsites*sizeof(float));
	fileThetaA.close();
	
	stringstream ssThetaB;
	ssThetaB << "./data_VM_dynamics/VM_thetaB_v0=" << v0 << "_eta=" << eta << "_rho0=" << rho0 << "_R=" << Robs << "_alpha=" << alpha << "_LX=" << LX << "_LY=" << LY << "_init=" << init << "_ran=" << RAN << "_t=" << t << ".bin";
	string nameThetaB = ssThetaB.str();
	ofstream fileThetaB(nameThetaB.c_str(),ios::binary);
	fileThetaB.write(reinterpret_cast<const char*>(thetaB.data()), Nsites*sizeof(float));
	fileThetaB.close();
}

//Export particle positions and orientations in a file.
void exportParticles(const double &v0, const double &eta, const double &rho0, const double &Robs, const double &alpha, const int &LX, const int &LY, const double &t, const int &init, const int &RAN, const int &Npart, const vector<particle> &PART)
{
	//Creation of the file.
	static const int dossier=system("mkdir -p ./data_VM_particles/");
	stringstream ssPart;
	ssPart << "./data_VM_particles/VM_particles_v0=" << v0 << "_eta=" << eta << "_rho0=" << rho0 << "_R=" << Robs << "_alpha=" << alpha << "_LX=" << LX << "_LY=" << LY << "_init=" << init << "_ran=" << RAN << "_t=" << t << ".bin";
	string namePart = ssPart.str();
	ofstream filePart(namePart.c_str(),ios::binary);
	
	//Write in the file.
	for (int i=0;i<Npart;i++)
	{
		float part[3]={static_cast<float>(PART[i].x),static_cast<float>(PART[i].y),static_cast<float>(PART[i].theta)};
		filePart.write(reinterpret_cast<const char*>(part), 3*sizeof(float));
	}
}

//Read parameters from command line.
void ReadCommandLine(int argc, char** argv, double &v0, double &eta, double &rho0, double &Robs, double &alpha, int &LX, int &LY, int &tmax, int &init, int &RAN, int &THREAD_NUM)
{
 	for( int i = 1; i<argc; i++ )
	{
		
		if (strstr(argv[i], "-v0=" ))
		{
			v0=atof(argv[i]+4);
		}
		else if (strstr(argv[i], "-eta=" ))
		{
			eta=atof(argv[i]+5);
		}
		else if (strstr(argv[i], "-rho0=" ))
		{
			rho0=atof(argv[i]+6);
		}
		else if (strstr(argv[i], "-Robs=" ))
		{
			Robs=atof(argv[i]+6);
		}
		else if (strstr(argv[i], "-alpha=" ))
		{
			alpha=atof(argv[i]+7);
		}
		else if (strstr(argv[i], "-LX=" ))
		{
			LX=atof(argv[i]+4);
		}
		else if (strstr(argv[i], "-LY=" ))
		{
			LY=atof(argv[i]+4);
		}
		else if (strstr(argv[i], "-tmax=" ))
		{
			tmax=atoi(argv[i]+6);
		}
		else if (strstr(argv[i], "-init=" ))
		{
			init=atoi(argv[i]+6);
		}
		else if (strstr(argv[i], "-ran=" ))
		{
			RAN=atoi(argv[i]+5);
		}
		else if (strstr(argv[i], "-threads=" ))
		{
			THREAD_NUM=atoi(argv[i]+9);
		}
		else
		{
			cerr << "BAD ARGUMENT : " << argv[i] << endl;
			abort();
		}
	}
}

/////////////////////
///// MAIN CODE /////
/////////////////////

int main(int argc, char *argv[])
{
	//Physical parameters: v0=self-propulsion velocity, eta=noise parameter, rho0=average density, LX*LY=size of the box.
	double v0=0.5, eta=0.2, rho0=10., Robs=6, alpha=1;
	int LX=32, LY=32;
	
	//Numerical parameters: init=initial condition, tmax=maximal time, RAN=index of RNG, THREAD_NUM=number of threads.
	int init=2, tmax=100000, RAN=0, THREAD_NUM=4;

	//Read imported parameters in command line.
	ReadCommandLine(argc,argv,v0,eta,rho0,Robs,alpha,LX,LY,tmax,init,RAN,THREAD_NUM);
	
	//OpenMP.
	omp_set_dynamic(0);
	omp_set_num_threads(THREAD_NUM);
	cout << OMP_MAX_THREADS << " maximum threads on this node. " << THREAD_NUM << " threads will be used." << endl;
	
	//Number of particles.
	const int Npart=int(rho0*LX*LY);
	const double R2=Robs*Robs;
	
	//Start the random number generator.
	init_gsl_ran();
	cout << "GSL index (initial time) = " << RAN << "\n";
	for (int k=0; k<THREAD_NUM; k++)
	{
		gsl_rng_set(GSL_r[k],THREAD_NUM*RAN+k);
	}
	//set_hash_seed(12345u * RAN);
	
	//Creation of the file to export global averages.
	const int dossier=system("mkdir -p ./data_VM_averages/");
	stringstream ssAverages;
	ssAverages << "./data_VM_averages/VM_averages_v0=" << v0 << "_eta=" << eta << "_rho0=" << rho0 << "_R=" << Robs << "_alpha=" << alpha << "_LX=" << LX << "_LY=" << LY << "_init=" << init << "_ran=" << RAN << ".txt";
	string nameAverages = ssAverages.str();
	ofstream fileAverages(nameAverages.c_str(),ios::trunc);
	fileAverages.precision(6);
	
	//Initial state.
	vector<particle> PART;
	for (int k=0; k<Npart/2; k++)
	{
		particle partplus(LX,LY,R2,0,init);
		PART.push_back(partplus);
		particle partminus(LX,LY,R2,1,init);
		PART.push_back(partminus);
	}
	
	//Time evolution.
	for(int t=0; t<=tmax; t++)
	{
		//Export data.
		const vector<double> vs=VS(Npart,PART), va=VA(Npart,PART); //Order parameter VS and VA (sometime useful).
		const double vs_norm=sqrt(square(vs[0])+square(vs[1])), va_norm=sqrt(square(va[0])+square(va[1])); //norm of VS and VA.
		const vector<double> msd=MSD(Npart,PART); //Mean-square displacement.
		const double thetaA=THETAS(Npart,PART,0), thetaB=THETAS(Npart,PART,1); //Averaged angles.
		
		if (t%100==0)
		{
			cout << double(100*t)/double(tmax) << "% steps performed -t=" << t << " -thetaA=" << thetaA << " -thetaB=" << thetaB << " -vs=" << vs_norm << " -va=" << va_norm << " -MSD=" << msd[0] << " -R2=" << msd[1] << running_time.TimeRun(" ") << endl;
		}
		
		if (t%10==0)
		{
			fileAverages << t << " " << thetaA << " " << thetaB << " " <<  vs_norm << " " << va_norm << " " << msd[0] << " " << msd[1] << endl;
		}
			
		if (t>=18000 and t%10==0)
		{
			exportParticles(v0,eta,rho0,Robs,alpha,LX,LY,t,init,RAN,Npart,PART);
			//exportDensity(v0,eta,rho0,Robs,alpha,LX,LY,t,init,RAN,Npart,PART);
		}
		
		//Calculate the average orientation in the neighborhood of each particles.
		THETA_AVG(LX,LY,Npart,PART);
		
		//Update orientations and positions sequentially.
		#pragma omp parallel for default(shared) schedule(static)
		for (int i=0; i<Npart; i++)
		{
			//PART[i].update_orientation_angular_noise(eta);
			PART[i].update_orientation_vectorial_noise(eta);
			PART[i].update_position(v0,LX,LY,R2,alpha);			
		}
	}
	return 0;
}
