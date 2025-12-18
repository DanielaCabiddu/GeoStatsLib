// GEOSTATLIB - Sequential Indicator Simulation (SIS)
//
// This function performs Sequential Indicator Simulation (SIS) in parallel using OpenMP.

// LICENSE STATEMENT
// This file is part of GeoStatLib.

// DISCLAIMER
// This software is provided "as is" and any expressed or implied warranties, including,
// but not limited to, the implied warranties of merchantability and fitness for a particular
// purpose are disclaimed. In no event shall the authors and the MUSE members be liable for any direct,
// indirect, incidental, special, exemplary, or consequential damages
// (including, but not limited to, procurement of substitute goods or services; loss of use,
// data, or profits; or business interruption) however caused and on any theory of liability,
// whether in contract, strict liability, or tort (including negligence or otherwise) arising
// in any way out of the use of this software, even if advised of the possibility of such damage.


// Inclusione degli header necessari
#include "sis.h"                // Definizione della classe/funzioni SIS
#include "../geostats_inline.h" // Utility inline per geostatistica
#include "stats.h"              // Funzioni statistiche generali

// Inclusione condizionale se si usa cinolib (libreria per mesh)
#ifdef GEOSTATSLIB_USES_CINOLIB
#include <cinolib/profiler.h>
#include <cinolib/meshes/abstract_mesh.h>
#endif

#include <omp.h>                // Supporto per la parallelizzazione OpenMP

#include <iostream>
#include <map>
#include <queue>
#include <algorithm>
#include <cstdint>

/**
 * Funzione per eseguire simulazioni sequenziali ad indicatori (SIS) in parallelo
 *
 * @param nodes - punti su cui eseguire la simulazione (output)
 * @param input_data - dati di input (misurazioni note)
 * @param categories - vettore di categorie (valori interi discreti possibili)
 * @param variograms - modelli di variogramma per ogni categoria
 * @param n_sim - numero di simulazioni da eseguire
 * @param n_input_data - numero massimo di dati di input da considerare per ogni nodo
 * @param n_simulated_data - numero massimo di dati già simulati da considerare
 * @param search_radius_scale - fattore di scala per il raggio di ricerca
 */
void parallel_sis(std::vector<point3d> &nodes, std::vector<point3d> &input_data, const std::vector<int> categories, const std::vector<Variogram> variograms,
                  const uint n_sim, const uint n_input_data, const uint n_simulated_data, double search_radius_scale)
{
#if !defined(GEOSTATSLIB_USES_ARMADILLO)
    // Controllo iniziale: la libreria Armadillo è necessaria per le operazioni di algebra lineare
    std::cerr << "ARMADILLO Library is required to exploit " << __FUNCTION__ << std::endl;
    return SGSResults();
#else

    // Inizializzazione delle strutture dati principali
    uint n_centers = nodes.size();                // Numero di nodi da simulare
    std::vector<uint32_t> centerIndex(n_centers); // Indici dei nodi
    std::vector<short> guessed_cat(n_centers);    // Categorie finali stimate per i nodi

    // Inizializzazione degli indici dei nodi
    for (uint32_t i = 0; i < n_centers; i++)
        centerIndex.at(i) = i;

    // Inizializzazione del generatore di numeri casuali con seed fisso per riproducibilità
    std::mt19937 gg(42);
    std::cout << "*** Starting sIs " << endl;

    // Preparazione delle variabili indicatrici per ogni categoria
    std::vector<std::vector<unsigned short>> indicator_variables;
    std::vector<short> variable(input_data.size());

    // Contatori per calcolare la moda (categoria più frequente) dopo tutte le simulazioni
    std::vector<std::vector<unsigned int>> cat_counts(centerIndex.size(), std::vector<unsigned int>(categories.size(), 0));

    // Calcolo delle probabilità marginali per ogni categoria
    std::vector<double> marginal_probability(categories.size(), 0);

    // Costruzione delle variabili indicatrici: per ogni categoria, creo un vettore
    // dove ogni elemento è 1 se il dato corrispondente appartiene a quella categoria, 0 altrimenti
    for(uint j = 0; j < categories.size(); j++) {
        std::vector<unsigned short> indicator_variable(input_data.size());

        for(uint k = 0; k < indicator_variable.size(); k++) {
            if(input_data.at(k).get_value(0) == categories.at(j)) {
                indicator_variable.at(k) = 1;
                marginal_probability.at(j) += 1;
            }
            else
                indicator_variable.at(k) = 0;
        }
        indicator_variables.push_back(indicator_variable);
    }

    // Normalizzazione delle probabilità marginali
    for(uint j = 0; j < categories.size(); j++)
        marginal_probability.at(j) = marginal_probability.at(j)/input_data.size();

    // Salvo i valori originali dei dati di input e li sostituisco con indici
    // per ottimizzare l'accesso con la struttura ad albero di ricerca
    for(unsigned int k = 0; k < input_data.size(); k++) {
        variable.at(k) = input_data.at(k).get_value(0);
        input_data.at(k).set_value(0, k);
    }

    // Creazione struttura di ricerca spaziale efficiente per i dati di input
    nn_search3d tree(input_data.begin(), input_data.end());

    // Inizializzazione delle variabili indicatrici per i nodi simulati
    for(unsigned int index = 0; index < centerIndex.size(); index++) {
        nodes.at(index).set_value(0, index);
    }

    // Struttura efficiente per memorizzare le PDF (funzioni di densità di probabilità)
    // per ogni simulazione, nodo e categoria
    std::vector<double> pdfs(n_sim * centerIndex.size() * categories.size(), 0.0);

    // Funzione helper per accedere alle PDF in modo efficiente
    auto getPdf = [&](size_t sim, size_t node, size_t cat) -> double& {
        return pdfs[sim * centerIndex.size() * categories.size() + node * categories.size() + cat];
    };

    // Inizializzazione della PDF media su tutte le simulazioni
    std::vector<std::vector<double>> avg_pdf(centerIndex.size(), std::vector<double>(categories.size(), 0.0));

    // Struttura per accumulare i conteggi di tutte le simulazioni, thread-safe
    std::vector<std::vector<unsigned int>> thread_safe_cat_counts(centerIndex.size(), std::vector<unsigned int>(categories.size(), 0));

// Inizio della sezione parallela OpenMP
//#pragma omp parallel
    {
        // Ogni thread usa copie locali delle strutture dati per evitare conflitti
        std::vector<std::vector<unsigned int>> local_cat_counts(centerIndex.size(), std::vector<unsigned int>(categories.size(), 0));
        std::vector<std::vector<double>> local_avg_pdf(centerIndex.size(), std::vector<double>(categories.size(), 0.0));

        // Ogni thread ha il proprio generatore di numeri casuali con seed diversi
        unsigned int thread_id = omp_get_thread_num();
        unsigned int thread_seed = 42 + thread_id;
        std::mt19937 thread_gg(thread_seed);

// Distribuisce le n_sim simulazioni tra i thread disponibili
//#pragma omp parallel
{
    //#pragma omp for
        for(unsigned int n = 0; n < n_sim; n++)
        {
            std::cout << "ITERATION N° " << n << " on thread " << omp_get_thread_num() << std::endl;

            // Copia locale degli indici dei nodi, che viene mescolata per ogni simulazione
            // per avere un percorso casuale diverso attraverso i nodi
            std::vector<uint32_t> thread_centerIndex = centerIndex;
            // Deterministic shuffle per simulazione: seed derivato da n e thread_id per evitare ripetizioni
            uint64_t sh64 = 424242ull + static_cast<uint64_t>(n) * 1000003ull + static_cast<uint64_t>(thread_id);
            unsigned shseed = static_cast<unsigned>(sh64 ^ (sh64 >> 32));
            std::mt19937 shuffle_gg(shseed);
            shuffle(thread_centerIndex.begin(), thread_centerIndex.end(), shuffle_gg);

            std::vector<short> rs(nodes.size());  // Categorie simulate per questa iterazione

            // Deterministic seed unique per simulation run (never repeats even if #simulations > #threads)
            // Combine base constant, simulation index and thread id with a large multiplier and fold 64->32
            uint64_t seed64 = 12345ull + static_cast<uint64_t>(n) * 1000003ull + static_cast<uint64_t>(thread_id);
            unsigned seed = static_cast<unsigned>(seed64 ^ (seed64 >> 32));
            std::default_random_engine g(seed);
            std::uniform_real_distribution<double> distr(0, 1);

            // Struttura per la ricerca efficiente dei nodi già simulati in questa iterazione
            nn_search3d already_sim_tree;
            std::vector<point3d> v_n;
            v_n.reserve(centerIndex.size() / 10);  // Pre-allocazione di memoria

            // Variabile locale per ogni simulazione per evitare data race
            std::vector<std::vector<unsigned short>> already_sim_indicator_variables(centerIndex.size(), std::vector<unsigned short>(categories.size(), 0));

            // Loop su tutti i nodi (in ordine casuale)
            for(unsigned int ind = 0; ind < thread_centerIndex.size(); ind++)
            {
                std::vector<double> result(categories.size());  // PDF per ogni categoria
                unsigned int index = thread_centerIndex.at(ind);  // Indice del nodo attuale

// Loop parallelo sulle categorie per calcolare le PDF
//#pragma omp parallel for
                for(uint cat = 0; cat < categories.size(); cat++)
                {
                    // Recupero il modello di covarianza per questa categoria
                    covariance covar(variograms.at(cat));
                    point3d *center_OK = &nodes.at(index);  // Nodo attuale

                    double OK_mean = 0.0;  // Media del kriging ordinario
                    double OK_var = 0.0;   // Varianza del kriging ordinario
                    bool data_inside_this_cell = false;  // Flag per dati presenti nella cella

                    // Cerca i dati di input vicini a questo nodo
                    std::vector<point3d> near, as_near;
                    std::vector<double> dists;

                    // Ricerca dei dati di input più vicini usando l'algoritmo di ricerca per ottanti
                    if (input_data.size() > 0)
                        near = get_nearest_by_octanct(tree, *center_OK, search_radius_scale * covar.v.get_maxrange(),
                                                      covar.v, n_input_data, 40, search_radius_scale);

                    // Ricerca dei nodi già simulati in questa iterazione (dopo un certo numero di nodi simulati)
                    if(ind > 4) {
                        as_near = get_nearest_by_octanct(already_sim_tree, *center_OK, covar.v.get_maxrange(),
                                                         covar.v, n_simulated_data, 40, search_radius_scale);
                    }

                    // Se non ci sono dati nella cella, procedi con il kriging
                    if(!data_inside_this_cell) {
                        // Converti i dati di input vicini in valori della variabile indicatrice
                        for(int k = near.size() - 1; k >= 0; k--) {
                            unsigned int l = near.at(k).get_value(0);
                            near.at(k).set_value(0, indicator_variables.at(cat).at(l));
                        }

                        // Aggiungi i nodi già simulati ai dati vicini
                        for(int k = as_near.size() - 1; k >= 0; k--) {
                            unsigned int l = as_near.at(k).get_value(0);
                            as_near.at(k).set_value(0, already_sim_indicator_variables.at(l).at(cat));
                            near.push_back(as_near.at(k));
                        }

                        // Rimuovi eventuali duplicati nei dati vicini
                        std::vector<point3d> unique_near;
                        for (const auto& point : near) {
                            bool unique = true;
                            for(auto& point2 : unique_near) {
                                if(dist(point, point2) < 1)
                                    unique = false;
                            }
                            if(unique)
                                unique_near.push_back(point);
                        }
                        near = unique_near;

                        std::vector<point3d>().swap(unique_near);

                        // Esegui il kriging ordinario se ci sono dati vicini
                        if(near.size() > 0) {
                            if(compute_ordinary_kriging(*center_OK, near, covar, OK_mean, OK_var)) {
                                // Limita il risultato del kriging all'intervallo [0,1]
                                if(OK_mean < 0)
                                    OK_mean = 0;
                                if(OK_mean > 1)
                                    OK_mean = 1;
                                result.at(cat) = OK_mean;
                            }
                            else {
                                result.at(cat) = NO_ESTIMATE;  // Nessuna stima disponibile
                            }
                        }
                    }
                    std::vector<point3d>().swap(near);
                } // Fine loop sulle categorie

                // Normalizzazione delle PDF per garantire che sommino a 1
                double cumulative = 0.0;
                for(uint j = 0; j < categories.size(); j++) {
                    // Aggiungi un piccolo epsilon per evitare valori zero
                    if(result.at(j) < pdf_epsilon)
                        result.at(j) = result.at(j) + pdf_epsilon;
                    cumulative += result.at(j);
                }

                // Controllo errori: la somma deve essere positiva
                if(cumulative <= 0)
                    exit(-223);

                // Normalizzazione finale
                for(uint j = 0; j < categories.size(); j++) {
                    result.at(j) = result.at(j) / cumulative;
                }

                // Salva la PDF per questa simulazione e nodo
                for(uint j = 0; j < categories.size(); j++) {
                    getPdf(n, index, j) = result.at(j);
                }

                // Calcola la CDF (funzione di distribuzione cumulativa)
                for(uint j = 1; j < categories.size(); j++) {
                    result.at(j) += result.at(j-1);
                }

                // Genera un numero casuale e seleziona la categoria corrispondente
                double rand_value = distr(g);
                double guessed_cat_index = 0;

                // Cerca il primo valore della CDF maggiore del numero casuale
                for(unsigned int j = 0; j < categories.size(); j++) {
                    guessed_cat_index = j;
                    if(result.at(j) > rand_value)
                        break;
                }

                // Salva la categoria simulata per questo nodo
                rs.at(index) = guessed_cat_index;

                // Aggiorna le variabili indicatrici per i nodi già simulati
                std::vector<unsigned short> var(categories.size(), 0);
                var.at(guessed_cat_index) = 1;
                already_sim_indicator_variables.at(index) = var;

                // Aggiorna i contatori locali e le PDF medie per questo thread
                local_cat_counts[index][rs.at(index)]++;
                for(unsigned int j = 0; j < categories.size(); j++)
                {
                    local_avg_pdf[index][j] += getPdf(n, index, j) / n_sim;
                }

                // Aggiungi il nodo simulato alla struttura di ricerca per i nodi già simulati
                if(ind < 2)
                {
                    v_n.push_back(nodes.at(index));
                }
                else if(ind == 2) {
                    v_n.push_back(nodes.at(index));
                    already_sim_tree.set_points(v_n.begin(), v_n.end());  // Inizializza l'albero
                }
                else if(ind > 2)
                    already_sim_tree.insert_point(nodes.at(index));  // Inserisci il nodo nell'albero

                std::vector<double>().swap(result);
            } // Fine loop sui nodi

            // Pulizia delle strutture temporanee di questa simulazione
            std::vector<point3d>().swap(v_n);
            already_sim_tree.clear();
            std::vector<uint32_t>().swap(thread_centerIndex);
        } // Fine loop sulle simulazioni
    }

// Sezione critica per combinare i risultati di tutti i thread in modo thread-safe
//#pragma omp critical
        {
            for(unsigned int index = 0; index < centerIndex.size(); index++) {
                for(unsigned int j = 0; j < categories.size(); j++) {
                    thread_safe_cat_counts[index][j] += local_cat_counts[index][j];
                    avg_pdf[index][j] += local_avg_pdf[index][j];
                }
            }
        }
    } // Fine sezione parallela OpenMP

    // Salvataggio delle PDF medie su file
    for(unsigned int j = 0; j < categories.size(); j++) {
        std::ofstream file;
        file.open("pdf_cat_" + std::to_string(categories.at(j)) + ".txt");
        for(unsigned int index = 0; index < centerIndex.size(); index++) {
            file << avg_pdf.at(index).at(j) << std::endl;
        }
        file.close();
    }

    // Applicazione del criterio MAP (Maximum A Posteriori)
    // Per ogni nodo, trova la categoria più frequente nelle simulazioni
    std::cout << "Searching for best guesses" << std::endl;
    for(unsigned int index = 0; index < centerIndex.size(); index++) {
        unsigned int best = 0, best_index = 0;
        for(unsigned int k = 0; k < categories.size(); k++) {
            if(best < thread_safe_cat_counts[index][k]) {
                best = thread_safe_cat_counts[index][k];
                best_index = k;
            }
        }
        // Salva la categoria più frequente come risultato finale
        guessed_cat.at(index) = categories.at(best_index);
        nodes.at(index).set_value(0, guessed_cat.at(index));
    }

#endif // ARMADILLO conditional
}

#if defined(GEOSTATSLIB_USES_ARMADILLO) && defined(GEOSTATSLIB_USES_CINOLIB)
template<class M, class V, class E, class P>
void parallel_sis(std::vector<point3d> &nodes, const cinolib::AbstractMesh<M, V, E, P> &mesh, std::vector<point3d> &input_data, const std::vector<int> categories, const std::vector<Variogram> variograms, const uint n_sim, const uint n_input_data, const uint n_simulated_data, double search_radius_scale)
{
#if !defined(GEOSTATSLIB_USES_ARMADILLO)
    // Controllo iniziale: la libreria Armadillo è necessaria per le operazioni di algebra lineare
    std::cerr << "ARMADILLO Library is required to exploit " << __FUNCTION__ << std::endl;
    return SGSResults();
#else

    // Inizializzazione delle strutture dati principali
    uint n_centers = nodes.size();                // Numero di nodi da simulare
    std::vector<uint32_t> centerIndex(n_centers); // Indici dei nodi
    std::vector<short> guessed_cat(n_centers);    // Categorie finali stimate per i nodi

    // Inizializzazione degli indici dei nodi
    for (uint32_t i = 0; i < n_centers; i++)
        centerIndex.at(i) = i;

    // Inizializzazione del generatore di numeri casuali con seed fisso per riproducibilità
   // std::mt19937 gg(123);
    std::cout << "*** Starting sIs " << endl;

    // Preparazione delle variabili indicatrici per ogni categoria
    std::vector<std::vector<unsigned short>> indicator_variables;
    std::vector<short> variable(input_data.size());

    // Contatori per calcolare la moda (categoria più frequente) dopo tutte le simulazioni
    std::vector<std::vector<unsigned int>> cat_counts(centerIndex.size(), std::vector<unsigned int>(categories.size(), 0));

    // Calcolo delle probabilità marginali per ogni categoria
    std::vector<double> marginal_probability(categories.size(), 0);

    // Costruzione delle variabili indicatrici: per ogni categoria, creo un vettore
    // dove ogni elemento è 1 se il dato corrispondente appartiene a quella categoria, 0 altrimenti
    for(uint j = 0; j < categories.size(); j++) {
        std::vector<unsigned short> indicator_variable(input_data.size());

        for(uint k = 0; k < indicator_variable.size(); k++) {
            if(input_data.at(k).get_value(0) == categories.at(j)) {
                indicator_variable.at(k) = 1;
                marginal_probability.at(j) += 1;
            }
            else
                indicator_variable.at(k) = 0;
        }
        indicator_variables.push_back(indicator_variable);
    }

    // Normalizzazione delle probabilità marginali
    for(uint j = 0; j < categories.size(); j++)
        marginal_probability.at(j) = marginal_probability.at(j)/input_data.size();

    // Salvo i valori originali dei dati di input e li sostituisco con indici
    // per ottimizzare l'accesso con la struttura ad albero di ricerca
    for(unsigned int k = 0; k < input_data.size(); k++) {
        variable.at(k) = input_data.at(k).get_value(0);
        input_data.at(k).set_value(0, k);
    }

    // Creazione struttura di ricerca spaziale efficiente per i dati di input
    nn_search3d tree(input_data.begin(), input_data.end());

    // Inizializzazione delle variabili indicatrici per i nodi simulati
    for(unsigned int index = 0; index < centerIndex.size(); index++) {
        nodes.at(index).set_value(0, index);
    }

    // Struttura efficiente per memorizzare le PDF (funzioni di densità di probabilità)
    // per ogni simulazione, nodo e categoria
    std::vector<double> pdfs(n_sim * centerIndex.size() * categories.size(), 0.0);

    // Funzione helper per accedere alle PDF in modo efficiente
    auto getPdf = [&](size_t sim, size_t node, size_t cat) -> double& {
        return pdfs[sim * centerIndex.size() * categories.size() + node * categories.size() + cat];
    };

    // Inizializzazione della PDF media su tutte le simulazioni
    std::vector<std::vector<double>> avg_pdf(centerIndex.size(), std::vector<double>(categories.size(), 0.0));

    // Struttura per accumulare i conteggi di tutte le simulazioni, thread-safe
    std::vector<std::vector<unsigned int>> thread_safe_cat_counts(centerIndex.size(), std::vector<unsigned int>(categories.size(), 0));

// Inizio della sezione parallela OpenMP
#pragma omp parallel
    {
        // Ogni thread usa copie locali delle strutture dati per evitare conflitti
        std::vector<std::vector<unsigned int>> local_cat_counts(centerIndex.size(), std::vector<unsigned int>(categories.size(), 0));
        std::vector<std::vector<double>> local_avg_pdf(centerIndex.size(), std::vector<double>(categories.size(), 0.0));

        // Ogni thread ha il proprio generatore di numeri casuali con seed diversi
        unsigned int thread_id = omp_get_thread_num();
        unsigned int thread_seed = 123 + thread_id;
        std::mt19937 thread_gg(thread_seed);

// Distribuisce le n_sim simulazioni tra i thread disponibili
#pragma omp for schedule(static)
        for(unsigned int n = 0; n < n_sim; n++)
        {
            std::cout << "ITERATION N° " << n << " on thread " << omp_get_thread_num() << std::endl;


            //std::map<uint, point3d> alreadySim;

            std::vector<bool> is_already_simulated(mesh.num_polys(), false);


            // Copia locale degli indici dei nodi, che viene mescolata per ogni simulazione
            // per avere un percorso casuale diverso attraverso i nodi
            std::vector<uint32_t> thread_centerIndex = centerIndex;
            // Deterministic shuffle per simulazione: seed derivato da n e thread_id per evitare ripetizioni
            uint64_t sh64 = 424242ull + static_cast<uint64_t>(n) * 1000003ull + static_cast<uint64_t>(thread_id);
            unsigned shseed = static_cast<unsigned>(sh64 ^ (sh64 >> 32));
            std::mt19937 shuffle_gg(shseed);
            shuffle(thread_centerIndex.begin(), thread_centerIndex.end(), shuffle_gg);

            std::vector<short> rs(nodes.size());  // Categorie simulate per questa iterazione

            // Deterministic seed unique per simulation run (never repeats even if #simulations > #threads)
            // Combine base constant, simulation index and thread id with a large multiplier and fold 64->32
            uint64_t seed64 = 12345ull + static_cast<uint64_t>(n) * 1000003ull + static_cast<uint64_t>(thread_id);
            unsigned seed = static_cast<unsigned>(seed64 ^ (seed64 >> 32));
            std::default_random_engine g(seed);
            std::uniform_real_distribution<double> distr(0, 1);

            // Struttura per la ricerca efficiente dei nodi già simulati in questa iterazione
            nn_search3d already_sim_tree( 0.3 * nodes.size());
            std::vector<point3d> v_n;
            v_n.reserve(centerIndex.size() / 10);  // Pre-allocazione di memoria

            // Variabile locale per ogni simulazione per evitare data race
            std::vector<std::vector<unsigned short>> already_sim_indicator_variables(centerIndex.size(), std::vector<unsigned short>(categories.size(), 0));

            // Loop su tutti i nodi (in ordine casuale)
            for(unsigned int ind = 0; ind < thread_centerIndex.size(); ind++)
           // int ind = 0;
            {
                
                std::vector<double> result(categories.size());  // PDF per ogni categoria
                unsigned int index = thread_centerIndex.at(ind);  // Indice del nodo attuale
                unsigned int local_id = nodes.at(index).get_value(0);

                //index = 16887; // For testing purposes, set index to a specific value
// Loop parallelo sulle categorie per calcolare le PDF
//#pragma omp parallel for
                for(uint cat = 0; cat < categories.size(); cat++)
                {
                    // Recupero il modello di covarianza per questa categoria
                    covariance covar(variograms.at(cat));
                    point3d *center_OK = &nodes.at(index);  // Nodo attuale

                    // setup rotation matrix for anisotropic search.
                    // the variogram rotation matrix is embedded in the covariance object
                    auto rotmat = rotationMatrix(covar.v.get_roll(), covar.v.get_pitch(), covar.v.get_azimuth());

                    double OK_mean = 0.0;  // Media del kriging ordinario
                    double OK_var = 0.0;   // Varianza del kriging ordinario
                    bool data_inside_this_cell = false;  // Flag per dati presenti nella cella

                    // Cerca i dati di input vicini a questo nodo
                    std::vector<point3d> near, as_near;
                    std::vector<double> dists;
                    std::map<uint, double> near_simulated;

                 


                    // Ricerca dei dati di input più vicini usando l'algoritmo di ricerca per ottanti
                    if (input_data.size() > 0)
                    {
                        try 
                        {
                                near = get_nearest_by_octanct(tree, *center_OK, search_radius_scale * covar.v.get_maxrange(),
                                      covar.v, n_input_data, 40, search_radius_scale);
       
                        } 
                        catch (const std::exception& e) 
                        {
                            std::cout << "Exception in get_nearest_by_octanct: " << e.what() << std::endl;
                        }
                    }



                    // Ricerca dei nodi già simulati in questa iterazione (dopo un certo numero di nodi simulati)
                    if(ind > 4 && ind <= thread_centerIndex.size()* 0.2)
                    {
                        as_near = get_nearest_by_octanct(already_sim_tree, *center_OK, covar.v.get_maxrange(),
                                                         covar.v, n_simulated_data, 40, search_radius_scale);
                    }
                    else
                    {
                        uint count_near_simulated = 0;
                        std::vector<bool> visited(mesh.num_polys(), false);
                        std::queue<uint> pids_to_be_visited;
                        std::set<uint> added;

                        pids_to_be_visited.push(local_id);
                        added.insert(local_id);
                        int counter = 0;

                        while (count_near_simulated < n_simulated_data)
                        {
                            if (pids_to_be_visited.empty())
                                break;
                            uint curr = pids_to_be_visited.front();
                            pids_to_be_visited.pop();

                            visited.at(curr) = true;
                            counter++;

                            for (uint pid : mesh.adj_p2p(curr))
                            {
                                if (near_simulated.find(pid) != near_simulated.end())
                                    continue;

                                //auto it = alreadySim.find(pid);

                                //if (it != alreadySim.end())
                                if(is_already_simulated.at(pid))
                                {

                                    const cinolib::vec3d center = mesh.poly_centroid(pid);

                                    point3d punto({center.x(), center.y(), center.z()}, {static_cast<double>(pid)});
                                    // ellipsoid neighbourhood search
                                    // check if punto is in the anisotropy elipsoid
                                    if (!isDistanceVectorGreaterThanAxis(search_radius_scale * covar.v.get_maxrange(), search_radius_scale * covar.v.get_minrange(),
                                                                         search_radius_scale * covar.v.get_zrange(),
                                                                         rotmat,
                                                                         punto.get(0), punto.get(1), punto.get(2),
                                                                         center_OK->get(0), center_OK->get(1), center_OK->get(2)))
                                    {

                                        count_near_simulated++;
                                        near_simulated.insert(std::pair<uint, double>(pid, pid));
                                    }
                                }

                                if (count_near_simulated == n_simulated_data)
                                    break;

                                for (uint adj_pids : mesh.adj_p2p(curr))
                                {
                                    double distance = mesh.poly_centroid(adj_pids).dist_sqrd(mesh.poly_centroid(local_id));

                                    if (added.find(adj_pids) == added.end() && distance < (search_radius_scale * covar.v.get_maxrange()) *
                                                                                            (search_radius_scale * covar.v.get_maxrange()))
                                    {
                                        pids_to_be_visited.push(adj_pids);
                                        added.insert(adj_pids);
                                    }

                                }
                            }
                        }

                        for (const std::pair<uint, double> &p : near_simulated)
                        {

                            const cinolib::vec3d center = mesh.poly_centroid(p.first);

                            // check if points already simulated are too close to sampled points
                            uint i = static_cast<uint>(p.second);

                            point3d punto({center.x(), center.y(), center.z()}, { nodes.at(i).get_value(0) });
                            /*bool unique = true;
                            for (auto &n : near)
                            {
                                if (dist(n, punto) < 0.25 * edge_avg)
                                {
                                    unique = false;
                                    break;
                                }
                            }
                            if (unique)*/
                            as_near.push_back(punto);


                        }
                    }

                    std::map<uint, double>().swap(near_simulated);



                    // Se non ci sono dati nella cella, procedi con il kriging
                    if(!data_inside_this_cell) {
                        // Converti i dati di input vicini in valori della variabile indicatrice
                        for(int k = near.size() - 1; k >= 0; k--) {
                            unsigned int l = near.at(k).get_value(0);
                            near.at(k).set_value(0, indicator_variables.at(cat).at(l));
                        }

                        // Aggiungi i nodi già simulati ai dati vicini
                        for(int k = as_near.size() - 1; k >= 0; k--) {
                            unsigned int l = as_near.at(k).get_value(0);
                            as_near.at(k).set_value(0, already_sim_indicator_variables.at(l).at(cat));
                            
                            
                            near.push_back(as_near.at(k));
                        }

                        

                        // Rimuovi eventuali duplicati nei dati vicini
                        std::vector<point3d> unique_near;
                        for (const auto& point : near) {
                            bool unique = true;
                            for(auto& point2 : unique_near) {
                                if(dist(point, point2) < 1)
                                    unique = false;
                            }
                            if(unique)
                                unique_near.push_back(point);
                        }
                        near = unique_near;

                        std::vector<point3d>().swap(unique_near);

                        // Esegui il kriging ordinario se ci sono dati vicini
                        if(near.size() > 0) {
                            if(compute_ordinary_kriging(*center_OK, near, covar, OK_mean, OK_var)) {
                                // Limita il risultato del kriging all'intervallo [0,1]
                                if(OK_mean < 0)
                                    OK_mean = 0;
                                if(OK_mean > 1)
                                    OK_mean = 1;
                                result.at(cat) = OK_mean;
                            }
                            else {
                                result.at(cat) = NO_ESTIMATE;  // Nessuna stima disponibile
                            }
                        }
                    }
                    std::vector<point3d>().swap(near);

                    if(ind%50000 == 0)
                        std::cout << "Node: " << ind << " / " << thread_centerIndex.size() << " on category: " << cat << " @ simulation " << n << std::endl;
                } // Fine loop sulle categorie

                // Normalizzazione delle PDF per garantire che sommino a 1
                double cumulative = 0.0;
                for(uint j = 0; j < categories.size(); j++) {
                    // Aggiungi un piccolo epsilon per evitare valori zero
                    if(result.at(j) < pdf_epsilon)
                        result.at(j) = result.at(j) + pdf_epsilon;
                    cumulative += result.at(j);
                }

                // Controllo errori: la somma deve essere positiva
                if(cumulative <= 0)
                    exit(-223);

                // Normalizzazione finale
                for(uint j = 0; j < categories.size(); j++) {
                    result.at(j) = result.at(j) / cumulative;
                }

                // Salva la PDF per questa simulazione e nodo
                for(uint j = 0; j < categories.size(); j++) {
                    getPdf(n, index, j) = result.at(j);
                }

                // Calcola la CDF (funzione di distribuzione cumulativa)
                for(uint j = 1; j < categories.size(); j++) {
                    result.at(j) += result.at(j-1);
                }

                // Genera un numero casuale e seleziona la categoria corrispondente
                double rand_value = distr(g);
                double guessed_cat_index = 0;

                // Cerca il primo valore della CDF maggiore del numero casuale
                for(unsigned int j = 0; j < categories.size(); j++) {
                    guessed_cat_index = j;
                    if(result.at(j) > rand_value)
                        break;
                }

                // Salva la categoria simulata per questo nodo
                rs.at(index) = guessed_cat_index;

                // Aggiorna le variabili indicatrici per i nodi già simulati
                std::vector<unsigned short> var(categories.size(), 0);
                var.at(guessed_cat_index) = 1;
                already_sim_indicator_variables.at(index) = var;

                // Aggiorna i contatori locali e le PDF medie per questo thread
                local_cat_counts[index][rs.at(index)]++;
                for(unsigned int j = 0; j < categories.size(); j++)
                {
                    local_avg_pdf[index][j] += getPdf(n, index, j) / n_sim;
                }

                // Aggiungi il nodo simulato alla struttura di ricerca per i nodi già simulati
                if( ind <= thread_centerIndex.size() * 0.2)
                {
                    already_sim_tree.insert_point(nodes.at(index));
                    //already_sim_tree.set_points(v_n.begin(), v_n.end());  // Inizializza l'albero
                }


                //alreadySim.insert(std::pair<uint, point3d>(local_id, nodes.at(index)));

                is_already_simulated.at(local_id) = true;

                std::vector<double>().swap(result);
            } // Fine loop sui nodi

            // Pulizia delle strutture temporanee di questa simulazione
            std::vector<point3d>().swap(v_n);
            already_sim_tree.clear();
            std::vector<uint32_t>().swap(thread_centerIndex);

            std::vector<bool>().swap(is_already_simulated);
        } // Fine loop sulle simulazioni

// Sezione critica per combinare i risultati di tutti i thread in modo thread-safe
#pragma omp critical
        {
            for(unsigned int index = 0; index < centerIndex.size(); index++) {
                for(unsigned int j = 0; j < categories.size(); j++) {
                    thread_safe_cat_counts[index][j] += local_cat_counts[index][j];
                    avg_pdf[index][j] += local_avg_pdf[index][j];
                }
            }
        }
    } // Fine sezione parallela OpenMP

    // Salvataggio delle PDF medie su file
    for(unsigned int j = 0; j < categories.size(); j++)
    {
        std::ofstream file;
        std::string filename = "pdf_cat_" + std::to_string(categories.at(j)) + ".txt";
        std::cout << "Saving PDFs to file: " << filename << std::endl;
        file.open(filename);
        if (!file.is_open())
            std::cerr << "Error opening file: " << filename << std::endl;
        else
        {
            for(unsigned int index = 0; index < centerIndex.size(); index++) {
                file << avg_pdf.at(index).at(j) << std::endl;
            }
            file.close();
        }
    }

    // Applicazione del criterio MAP (Maximum A Posteriori)
    // Per ogni nodo, trova la categoria più frequente nelle simulazioni
    std::cout << "Searching for best guesses" << std::endl;
    for(unsigned int index = 0; index < centerIndex.size(); index++) {
        unsigned int best = 0, best_index = 0;
        for(unsigned int k = 0; k < categories.size(); k++) {
            if(best < thread_safe_cat_counts[index][k]) {
                best = thread_safe_cat_counts[index][k];
                best_index = k;
            }
        }
        // Salva la categoria più frequente come risultato finale
        guessed_cat.at(index) = categories.at(best_index);
        nodes.at(index).set_value(0, guessed_cat.at(index));
    }

#endif // ARMADILLO conditional
}
#endif
