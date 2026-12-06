#  Voice-Based Secure Access System using DSP

**Course:** EEE 312 - Digital Signal Processing I Lab (CEP)  
**Institution:** University of Asia Pacific (UAP)

##  Problem Analysis
Traditional voice recognition systems are text-dependent (passphrase-based), meaning they can be easily spoofed if someone learns the exact words. Furthermore, they lack robustness against environmental noise. 

##  The Solution
This project introduces a **text-independent, open-set speaker verification system** built entirely in MATLAB. Instead of matching *what* is said, it extracts the anatomical fingerprint of the vocal tract to verify *who* is speaking. 

---

##  GUI Interface & Demonstrations

### Main Interface
The system features a modern, responsive UI built with `uifigure`.
![GUI Interface](images/gui_interface.png)

### Enrollment & Verification Process
| Enrollment | Gender Detection |
| :---: | :---: |
| ![Enroll](images/gui_enroll.png) | ![Gender](images/gui_gender.png) |

| Access Granted (Genuine) | Access Denied (Impostor) |
| :---: | :---: |
| ![Granted](images/gui_granted.png) | ![Denied](images/GUI%20Access%20Denied.png) |

---

##  System Architecture & DSP Pipeline

Here is the complete flow of how the signal is processed from raw audio to access decision.

### 1. Core DSP Pipeline
![DSP Pipeline](images/Diagram2_DSP%20Pipeline.png)

### 2. Main Entry & Enrollment Flow
| Main Entry Flow | Enrollment Flow |
| :---: | :---: |
| ![Main Entry](images/Diagram1_Main%20Entry%20Flow.png) | ![Enrollment Flow](images/Diagram3_Enrollment%20Flow.png) |

### 3. Verification & Evaluation Engine
| Verification & Decision | Evaluation Engine |
| :---: | :---: |
| ![Verification](images/Diagram4_Verification%20%26%20Decision(core).png) | ![Evaluation](images/Diagram5_Evaluation%20Engine.png) |

### 4. Poster Overview
![Poster Diagram](images/Diagram6_Poster%20Diagram.png)

---

##  Statistical Evaluation & Results

The system was rigorously tested using a dataset of 20 individuals. Here are the key performance metrics:

### 1. FAR / FRR & Equal Error Rate (EER)
The threshold is optimized automatically by finding the EER point where False Acceptance Rate equals False Rejection Rate.
![FAR FRR](images/eval_far_frr.png)

### 2. Accuracy vs Number of Users & Noise (SNR)
| Users | SNR (Noise Level) |
| :---: | :---: |
| ![Users](images/eval_users.png) | ![SNR](images/eval_snr.png) |

### 3. Trade-off Analysis (Moving Average Filter)
The system analyzes how increasing the filter length reduces noise but blurs speech harmonics.
| Filter Length vs Accuracy | Filter Response |
| :---: | :---: |
| ![MA Length](images/eval_ma.png) | ![Filter](images/eval_filter.png) |

### 4. Distance Distributions & Confusion Matrices
| Genuine vs Impostor Hist | Confusion Matrix |
| :---: | :---: |
| ![Hist](images/eval_hist.png) | ![CM](images/eval_cm.png) |

| Closed-Set ID Matrix | Method Comparison (Frame vs Mean) |
| :---: | :---: |
| ![ID CM](images/eval_idcm.png) | ![Methods](images/eval_methods.png) |

---

##  Key Features
- **Open-Set Rejection:** Impostors are rejected even if they speak the exact same words.
- **Robustness:** Tested against Additive White Gaussian Noise (AWGN) at various SNRs.
- **Moving Average Denoising:** Analyzes the trade-off between noise reduction and feature preservation.
- **Frame-Level Matching:** Uses nearest-neighbor Euclidean distance on MFCC frames for highly accurate matching.

##  How to Run
1. Clone the repository or download the `.m` file.
2. Open MATLAB (R2019b or newer).
3. Run `VoiceSecureSystem.m`.
4. **Enroll** a user (record 3 different sentences), then **Verify** by speaking any sentence.
5. Click **Statistical Evaluation** to generate the plots shown above (requires the `dataset` folder).

## 📁 Repository Structure
```text
DSP-Voice-Secure-Access-System/
│
├── VoiceSecureSystem.m      # Main GUI and DSP Engine
├── 📁 dataset/              # Folder for storing .wav files (20 users)
├── 📁 images/               # All diagrams, GUI screenshots, and plots
├── 📁 report/               # LaTeX source and final PDF report
├── .gitignore               # Ignores audio files and MATLAB autosaves
└── README.md                # Project documentation
