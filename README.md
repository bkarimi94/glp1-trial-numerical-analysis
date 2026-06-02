# GLP-1 Weight-Loss Eigen Analysis

## Overview

This project analyzes weight-loss patterns from selected GLP-1 obesity trials using Python, numerical linear algebra, and data visualization.

The main goal is to compare trial arms across different medications and identify a dominant time-pattern of weight change using covariance analysis and eigenvalue methods.

The project uses time-series data from selected GLP-1 trials, interpolates the trial arms onto a shared weekly grid, centers the data, builds a covariance matrix, applies Householder tridiagonalization, and estimates dominant eigenvectors using the power method and QR iteration.

## Motivation

I built this project to connect applied mathematics, numerical linear algebra, and real-world biomedical data.

As an applied mathematics student interested in software engineering and AI, I wanted to create a project that shows how mathematical algorithms can be implemented in code and used to analyze real datasets.

## Features

- Loads GLP-1 trial time-series data from CSV files
- Interpolates multiple trials onto a shared weekly grid
- Centers trial-arm data for covariance analysis
- Builds a covariance matrix from unified trial data
- Applies Householder tridiagonalization
- Uses the power method to estimate the dominant eigenvalue and eigenvector
- Uses QR iteration to compare eigenvalue estimates
- Visualizes the dominant time-pattern of weight change
- Visualizes projection scores for each trial arm
- Generates endpoint comparison plots for selected GLP-1 trials

## Methods Used

### Interpolation

Because the trials report data at different weeks, the project interpolates each trial arm onto a common weekly grid.

### Covariance Analysis

After organizing the data so that rows represent trial arms and columns represent time points, the data is centered and used to form a covariance matrix.

### Householder Tridiagonalization

The covariance matrix is reduced to tridiagonal form using Householder reflections. This makes the matrix easier to analyze using eigenvalue methods.

### Power Method

The power method is used to estimate the dominant eigenvalue and eigenvector, which represent the strongest shared time-pattern in the weight-loss data.

### QR Iteration

QR iteration is used as a second eigenvalue method to compare against the power method result.

## Technologies Used

- Python
- NumPy
- Matplotlib
- CSV data processing
- Numerical linear algebra
- Data visualization

## How to Run

1. Clone this repository.

```bash
git clone https://github.com/bkarimi94/glp1-weight-loss-eigen-analysis.git
cd glp1-weight-loss-eigen-analysis
```

2. Install dependencies.

```bash
pip install -r requirements.txt
```

3. Run the main eigen-analysis script.

```bash
python HouseholderMethod.py
```

4. Run the endpoint comparison plot.

```bash
python Project_Data.py
```

## Data Files

This project uses the following CSV files:

* `surmount1_timeseries.csv`
* `step1_timeseries.csv`
* `scale_timeseries.csv`

These files contain approximate trial-arm weight-change time-series data used for the analysis.

## Outputs

The scripts generate plots such as:

* Dominant time-pattern of weight change
* Projection scores by trial arm
* Mean weight-change comparison across selected GLP-1 trials

## What I Learned

Through this project, I practiced implementing numerical linear algebra algorithms from scratch and applying them to real-world data.

I also gained experience organizing time-series data, interpolating trial results onto a shared grid, comparing eigenvalue methods, and visualizing results in a way that connects mathematical methods to practical analysis.

## Future Improvements

* Add more GLP-1 trials
* Add source citations for each trial dataset
* Convert the scripts into reusable functions
* Add a Jupyter notebook walkthrough
* Add a Streamlit dashboard for interactive visualization
* Compare the custom eigenvalue methods against NumPy's built-in eigenvalue solvers
