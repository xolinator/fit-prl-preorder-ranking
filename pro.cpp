/*************************************************************************************************************************/
/*
*  Fakulta Informacnych Technologii VUT v Brne
*
*  Autor: Oliver Golec, xgolec00@stud.fit.vutbr.cz
*  Datum: 01. 05. 2022
*  Nazov suboru: pro.cpp
*  Predmet: PRL - Paralelne a Distribuovane Algoritmy
*  
* Projekt: Implementacia ulohy Priradenie Poradia Vrcholov Preorder za pomoci kniznice OpenMPI.
*/
/**************************************************************************************************************************/

#include <iostream>
#include <string>
#include <vector>
#include <mpi.h>
#include <cmath>

// For MPI_Send, MPI_Recv
#define MY_TAG 0

using namespace std;

/**
 * Calculates endpoints for current rank
 * @param source Source node
 * @param destination Destination node
 * @param rank Current processor rank
 */
void get_endpoints(int *source, int *destination, int rank)
{
    if(rank % 2 == 0)
        {
            *source = rank / 4;
            *destination = (rank / 2) + 1;
        }

    else
    {
        *source = (rank / 2) + 1;
        *destination = rank / 4;
    }
}

/**
 * Creates adjacency list
 * @param tree_size Number of nodes
 * @param destination Destination node for current rank  
 */
vector<int> create_adjacency_list(int tree_size, int destination)
{

    vector<int> adjacency;
    //Is root node
    if(destination == 0)
    {   
        // Get left child
        if(tree_size > 1)
        {
            adjacency.push_back(destination);
            adjacency.push_back(destination + 1);
        }

        // Get right child
        if(tree_size > 2)
        {
            adjacency.push_back(destination + 2);
            adjacency.push_back(destination + 3);
        }

        return adjacency;
    }

    // If is not root, automatically has a parent
    adjacency.push_back((destination - 1 ) * 2 + 1);
    adjacency.push_back((destination - 1 ) * 2);

    // Is not list node
    if((destination + 1) * 2 <= tree_size)
    {
        adjacency.push_back(destination * 4);
        adjacency.push_back((destination * 4) + 1);

        // Is parent to 2
        if(((destination + 1) * 2) + 1 <= tree_size)
        {
            adjacency.push_back((destination * 4) + 2);
            adjacency.push_back((destination * 4) + 3);
        }
    }

    return adjacency;
}

/**
 * Gets reverse path in the tree
 * @param rank Current processor rank
 * @param source Source node
 * @param destination Destination node
 */
int get_reverse(int rank, int source, int destination)
{   
    // Is not forward path
    if(source > destination)
    {
        return rank - 1;
    }

    return rank + 1;
}

/**
 * Calculates euler tour for the tree
 * @param adjacency Structure containing adjacency list
 * @param rank Current processor rank
 * @param source Source node
 * @param destination Destination node 
 */
int get_etour(vector<int> adjacency, int rank, int source, int destination)
{   
    // No successors for this path
    if(adjacency.size() == 2)
    {
        return adjacency[0];
    }

    int reverse = get_reverse(rank, source, destination);

    for(int i = 0 ; i < adjacency.size() - 2 ; i += 2)
    {   
        // Means that this path has a successor, is not one
        if(adjacency[i] == reverse)
        {
            return adjacency[i + 2];
        }
    }

    return adjacency[0];
}

/**
 * Sends Euler tour to all processes
 * @param etour Euler tour array
 * @param rank Rank of current processs 
 */
void distribute_etour(int *etour, int rank)
{
    MPI_Allgather(&etour[rank], 1, MPI_INT, etour, 1, MPI_INT, MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);
}

/**
 * Calculates suffix sum into array
 * @param etour Euler tour values
 * @param suffix_sum Array to store the values
 * @param size Tree size
 * @param weight Weight of current path
 * @param rank Process rank 
 */
void get_suffix_sum(int *etour, int *suffix_sum, int size, int weight, int rank)
{   
    int succ[size];
    suffix_sum[rank] = weight;

    MPI_Allgather(&suffix_sum[rank], 1, MPI_INT, suffix_sum, 1, MPI_INT, MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);

    if(etour[rank] != 0)
    {
        succ[rank] = etour[rank];
    }
    else
    {
        succ[rank] = rank;
        weight = 0;
    }

    MPI_Allgather(&succ[rank], 1, MPI_INT, succ, 1, MPI_INT, MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);

    for(int i = 0 ; i < log2(size) ; i++)
    {   

        suffix_sum[rank] = suffix_sum[rank] + suffix_sum[succ[rank]];

        MPI_Allgather(&suffix_sum[rank], 1, MPI_INT, suffix_sum, 1, MPI_INT, MPI_COMM_WORLD);
        MPI_Barrier(MPI_COMM_WORLD);

        succ[rank] = succ[succ[rank]];

        MPI_Allgather(&succ[rank], 1, MPI_INT, succ, 1, MPI_INT, MPI_COMM_WORLD);
        MPI_Barrier(MPI_COMM_WORLD);
    }
}

/**
 * Main function of this program
 * @param argc Number of command line parameters
 * @param argv Command line parameters 
 */
int main(int argc, char *argv[])
{ 
    int rank, size, weight, source, destination;
    string input_tree = argv[1];
    int node_count = input_tree.size();

    // Only one node
    if(node_count == 1)
    {
        cout << input_tree << endl;
        return 0;
    }

    MPI_Init(&argc, &argv);

    // Gets rank of current running cpu, identifier in the current hierarchy
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // Gets size of this communicator
    MPI_Comm_size(MPI_COMM_WORLD, &size); 
    MPI_Status status;

    // Gets source and destination node
    get_endpoints(&source, &destination, rank);

    int etour[size], suffix_sum[size];
    weight = source < destination ? 1 : 0;

    // Gets adjacency list
    vector<int> adjacency = create_adjacency_list(node_count, destination);

    // Gets etour for current rank (current path in the tree)
    int e = get_etour(adjacency, rank, source, destination);
    etour[rank] = e;

    //distribute_etour(etour, rank);
    MPI_Allgather(&etour[rank], 1, MPI_INT, etour, 1, MPI_INT, MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);

    // Calculates suffix sum
    get_suffix_sum(etour, suffix_sum, size, weight, rank);


    // Start of final part of preorder algorithm
    int preorder[size];
    int val;
    if(source < destination)
    {   
        val = node_count - suffix_sum[rank];
    }
    else
    {
        destination = -1;
        val = -1;
    }

    MPI_Send(&destination, 1, MPI_INT, 0, MY_TAG, MPI_COMM_WORLD);
    MPI_Send(&val, 1, MPI_INT, 0, MY_TAG, MPI_COMM_WORLD);

    if (rank == 0)
    {   
        for(int i = 0 ; i < size ; i++)
        {   
            int dst, val;
            MPI_Recv(&val, 1, MPI_INT, i, MY_TAG, MPI_COMM_WORLD, &status);
            MPI_Recv(&dst, 1, MPI_INT, i, MY_TAG, MPI_COMM_WORLD, &status);

            if (dst != -1)
            {   
                preorder[dst] = val;
            }
        }

        preorder[0] = 0;

        for(int i = 0 ; i < node_count ; i++)
        {   
            cout << input_tree[preorder[i]];
        }

        cout << endl;
    }

    MPI_Finalize();
    return 0;
}