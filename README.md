# Voice-Based Secure Access System using DSP

**Course:** EEE 312 - Digital Signal Processing I Lab (CEP)
**Institution:** University of Asia Pacific

##  Problem Analysis
Traditional voice systems are text-dependent (passphrase) and easily spoofed. 
##  Solution
A text-independent speaker verification system in MATLAB. It authenticates users by verifying *who* is speaking, extracting anatomical vocal tract features.

##  How it Works (DSP Pipeline)
1. **Preprocessing:** Moving Average filter (noise reduction) & Pre-emphasis.
2. **Feature Extraction:** MFCC (Mel-Frequency Cepstral Coefficients).
3. **Gender Detection:** Autocorrelation (Pitch) & PSD (HPS).
4. **Matching:** Frame-Level Nearest-Neighbor Euclidean Distance.

##  Key Features
- **Open-Set Rejection:** Impostors are rejected even if they speak the same words.
- **Robustness:** Tested against AWGN noise at various SNRs.
- **Statistical Evaluation:** Generates FAR/FRR curves and Equal Error Rate (EER).

##  GUI Preview
![GUI Screenshot](images/gui_screenshot.png)

##  How to Run
1. Open MATLAB (R2019b or newer).
2. Run `code/VoiceSecureSystem.m`.
3. Enroll users and test verification.

##  Pros & Cons
- **Pros:** Text-independent, noise-robust, optimized threshold via EER.
- **Cons:** Lacks liveness detection (vulnerable to replay attacks).
