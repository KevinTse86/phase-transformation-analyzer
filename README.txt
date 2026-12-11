Steel Ac1 / Ac3 Analyzer
========================

What it does
------------
Upload an Excel dilatometry file, select the temperature column and the (dL/L0)/% column,
enter target Ac1 and Ac3 ranges, and the app will automatically:

- smooth the thermal-expansion curve with Savitzky-Golay filtering;
- search for linear pre-transformation baseline / start tangent;
- search for end tangent / post-transformation baseline;
- calculate Ac1 and Ac3 from line intersections;
- report fitting ranges, line equations and R^2;
- draw the analysis figure;
- export result CSV and PNG.

Windows setup
-------------
1. Install Python 3.11 or 3.12.
2. Open CMD in this folder.
3. Run:

   pip install -r requirements.txt

4. Start the website:

   streamlit run app.py

5. A browser window should open automatically.
   If not, open the Local URL displayed in CMD, usually:

   http://localhost:8501

For your current files
----------------------
Your latest datasets use:
- Temperature: first column, header similar to ##Temp./°C
- Time: second column (do NOT use as X)
- Expansion signal: third column, (dL/Lo)/%

In the web app, select the first column as X and the third column as Y.

Important
---------
This is an ASTM-style tangent-intersection implementation, not a replacement for checking
the full applicable ASTM standard or metallurgical interpretation of unusual curves.
