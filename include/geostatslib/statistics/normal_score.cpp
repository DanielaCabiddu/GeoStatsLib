#include "normal_score.h"
#include "stats.h"

#include "../geostats_inline.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <math.h>
#include <random>
#include <vector>

using namespace std;

GEOSTATS_INLINE
normalscore normal_score(const vector<double> & input)
{
    normalscore output;

    output.x = input;

    sort(output.x.begin(),output.x.end());


//La parte successiva è quella che corrisponde a ppoints
    double a;
    if(input.size()<=10)
        a=3.0/8;
    else
        a=1.0/2;

    vector<double> pp;

    for(unsigned int l=1; l<=input.size(); l++)
    {
         pp.push_back( (l-a)/(input.size()+(1-a)-a));

         //cout<<(l-a)/(input.size()+(1-a)-a)<<endl;
    }

//La parte successiva è quella che corrisponde alla qnorm,
// ossia alla CDF normale inversa che, passata una probabilità,
// restituisce il valore assunto dalla distribuzione.

    for (unsigned int i=0; i<pp.size();i++)
    {
    output.nsco.push_back(NormalCDFInverse(pp[i]));
    //cout<<NormalCDFInverse(pp[i])<<endl;
    }

    vector<int> ordine=order(input);

    output.values= input;

    int j=0;
    for(int i : ordine)
    {
        output.values[j]=output.nsco[i];
        j+=1;
    }

    return output;
}






//GEOSTATS_INLINE
//normalscore normal_score(const vector<double> &input, const vector<double> &weight)
//{
//    normalscore output;
//    vector<double> weight_ordered(weight.size());

//    output.x = input;

//    double total_weights=0;
//    vector<int> index_ord = order(input);
//    for(uint j=0; j<weight.size(); j++)
//    {
//        weight_ordered.at(j) = weight.at(index_ord.at(j));
//        total_weights+=weight_ordered.at(j);
//    }

//    sort(output.x.begin(),output.x.end());


////La parte successiva è quella che corrisponde a ppoints
//    double a;
//    if(input.size()<=10)
//        a=3.0/8;
//    else
//        a=1.0/2;

//    vector<double> pp;
//double cumulative=0;
//double old_cumulative=0;
//    for(unsigned int l=0; l<input.size(); l++)
//    {
//        cumulative += weight_ordered.at(l)/total_weights;
//        pp.push_back( (cumulative + old_cumulative) / 2 );
//        old_cumulative=cumulative;

//    }

////La parte successiva è quella che corrisponde alla qnorm,
//// ossia alla CDF normale inversa che, passata una probabilità,
//// restituisce il valore assunto dalla distribuzione.

//    for (unsigned int i=0; i<pp.size();i++)
//    {
//        output.nsco.push_back(NormalCDFInverse(pp.at(i)));
//    //cout<<NormalCDFInverse(pp[i])<<endl;
//    }

//    output.values= input;

//    int j=0;
//    for(int i : index_ord)
//    {
//        output.values[j]=output.nsco[i];
//        j+=1;
//    }

//    return output;
//}






GEOSTATS_INLINE
vector<double> back_normal_score(const vector<double> & scores, const normalscore & ns ,const string & type_extrapolation, const double & min_value , const double & max_value)
{

    //Per poter fare la back transform è necessario prima capire come si vuole effettuare l'estrapolazione
    // dei valori. I casi possibili sono:
    // - nessuna estrapolazione: i valori minimi e massimi realmente campionati saranno rispettati
    //                           anche per le nuove misure stimate e quindi essi non saranno superati.
    // - estrapolazione basata sulla std: in questo caso si utilla la standard deviation dei dati originali
    //                                    campionati e si costruisce un intervallo di valori assumibili dalla
    //                                    trasformazione applicata sui nuovi dati simulati.
    // Quest'ultima strategia però può essere pericolosa perchè potrebbe far assumere alle misure anche
    // valori che non possono essere assunti (per esempio valori di concentrazioni minori di zero, oppure
    // valori di Ph minori di 0 e maggiori di 14). Quindi sarebbe poi necessario vincolare l'estrapolazione
    // anche ad informazioni note, specifiche di ciascuna misura.

    vector<double> output(scores);
    double min_x;
    double max_x;

    std::cout << "Type extrapolation: " << type_extrapolation << std::endl;



    if(type_extrapolation=="none")
    {
        min_x = * min_element(ns.x.begin(),ns.x.end());
        max_x = * max_element(ns.x.begin(),ns.x.end());
        std::cout << "Type extrapolation: " << type_extrapolation << std::endl;




        cout<<"min_x : "<<min_x<<"; Min Originali "<<*min_element(ns.x.begin(), ns.x.end())<<"; mean_x: "<<mean(ns.x)<<"; minimo di scores: "<<* min_element(scores.begin(),scores.end()) <<"; sd_x: "<<stdev(ns.x)<<endl;
        cout<<"max_x : "<<max_x<<"; Max Originali "<<*max_element(ns.x.begin(), ns.x.end())<<"; mean_x: "<<mean(ns.x) <<"; massimo di scores: "<<* max_element(scores.begin(),scores.end()) <<"; sd_x: "<<stdev(ns.x)<<endl;
    }
    else
    {
        if(min_value==DBL_MAX | max_value==DBL_MAX)
        {
            cerr<<"Non hai inserito i valori minimi e massimi della quantità misurata per l'estrapolazione"<<endl;
            return vector<double>();
        }
        std::cout << "Type extrapolation: " << type_extrapolation << std::endl;

        std::cout << "Extrapolation min: " << min_value << std::endl;
        std::cout << "Extrapolation max: " << max_value << std::endl;


        double mean_x = mean(ns.x);
        double sd_x = stdev(ns.x);

        min_x = *min_element(ns.x.begin(), ns.x.end()) - sd_x ;
        //min_x = mean_x + (* min_element(scores.begin(),scores.end()) * sd_x);
        cout<<"min_x : "<<min_x<<"; Min Originali "<<*min_element(ns.x.begin(), ns.x.end())<<"; mean_x: "<<mean_x <<"; minimo di scores: "<<* min_element(scores.begin(),scores.end()) <<"; sd_x: "<<sd_x<<endl;

        max_x = *max_element(ns.x.begin(), ns.x.end()) + sd_x ;
        //max_x = mean_x + (* max_element(scores.begin(),scores.end()) * sd_x);
        cout<<"max_x : "<<max_x<<"; Max Originali "<<*max_element(ns.x.begin(), ns.x.end())<<"; mean_x: "<<mean_x <<"; massimo di scores: "<<* max_element(scores.begin(),scores.end()) <<"; sd_x: "<<sd_x<<endl;

        if(min_x > * min_element(ns.x.begin(), ns.x.end()))
            min_x = * min_element(ns.x.begin(),ns.x.end());
        if(max_x < * max_element(ns.x.begin(), ns.x.end()))
            max_x = * max_element(ns.x.begin(),ns.x.end());

        if(min_x < * min_element(ns.x.begin(), ns.x.end()) & min_x<min_value)
            min_x = min_value;
        if(max_x > * max_element(ns.x.begin(), ns.x.end()) & max_x>max_value)
            max_x = max_value;

    }

    std::cout << "Extrapolation min: " << min_x << std::endl;
    std::cout << "Extrapolation max: " << max_x << std::endl;

    double min_sc = * min_element(scores.begin(), scores.end());
    double max_sc = * max_element(scores.begin(), scores.end());

    if(ns.x.size() != ns.nsco.size())
        std::cerr << "back_normal_score: ns.x.size()=" << ns.x.size()
                  << " != ns.nsco.size()=" << ns.nsco.size() << " — table inconsistent!\n";

    const size_t n = ns.x.size();

    // Extrapolation anchors must be strictly outside the sample score range so that
    // nsc is sorted and the paired x/y correspondence survives the independent sort in interpolin.
    // If min_sc >= ns.nsco[0] (simulation never went below the lowest sample score),
    // clamp the anchor just below it to maintain sorted order.
    double anchor_min_sc = (!ns.nsco.empty() && min_sc >= ns.nsco[0])
                           ? ns.nsco[0] - 1e-9 : min_sc;
    double anchor_max_sc = (!ns.nsco.empty() && max_sc <= ns.nsco[n-1])
                           ? ns.nsco[n-1] + 1e-9 : max_sc;

    if(anchor_min_sc != min_sc)
        std::cerr << "back_normal_score: min_sc=" << min_sc
                  << " >= ns.nsco[0]=" << ns.nsco[0]
                  << " — anchor clamped to " << anchor_min_sc << "\n";

    vector<double> xx(n+2);
    xx[0]=min_x;
    for(size_t i=0; i<n; i++)
        xx[i+1]=ns.x[i];
    xx[n+1]=max_x;

    vector<double> nsc(n+2);
    nsc[0]=anchor_min_sc;
    for(size_t i=0; i<n; i++)
        nsc[i+1]=ns.nsco[i];
    nsc[n+1]=anchor_max_sc;

//for(double f : nsc) cout<<"ns.nsco: "<<f<<endl;
//for(double f : xx) cout<<"ns.x: "<<f<<endl;

    output = interpolin(nsc , xx , scores);



    return output;
}



GEOSTATS_INLINE
normalscore normal_score(const vector<double> &input, const vector<double> &weight, bool iscdf)
{
    normalscore output;
    vector<double> weight_ordered(weight.size());

    output.x = input;

    double total_weights=0;
    vector<int> index_ord = order(input);

    for(uint j=0; j<weight.size(); j++)
    {
        weight_ordered.at(index_ord.at(j)) = weight.at(j);
        total_weights += weight.at(j);
    }

    sort(output.x.begin(),output.x.end());


    //La parte successiva è quella che corrisponde a ppoints
    double a;
    if(input.size()<=10)
        a=3.0/8;
    else
        a=1.0/2;

    vector<double> pp;
    if(!iscdf)
    {
        double cumulative=0;
        double old_cumulative=0;

        for(unsigned int l=0; l<input.size(); l++)
        {
            cumulative += weight_ordered.at(l)/total_weights;
            pp.push_back( (cumulative + old_cumulative) / 2 );
            old_cumulative=cumulative;
        }
    }
    else
        pp = weight;

    //La parte successiva è quella che corrisponde alla qnorm,
    // ossia alla CDF normale inversa che, passata una probabilità,
    // restituisce il valore assunto dalla distribuzione.

    for (unsigned int i=0; i<pp.size();i++)
    {
        output.nsco.push_back(NormalCDFInverse(pp.at(i)));
        //cout<<NormalCDFInverse(pp[i])<<endl;
    }

    output.values= input;

    int j=0;
    for(int i : index_ord)
    {
        output.values[j]=output.nsco[i];
        j++;
    }

    return output;
}
