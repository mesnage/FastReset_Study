PARAM_DE_TO_EN = dict(
    zip([
        'ACL Lipidlösliche Antiox Kap', 
        'ACU Uratunabhäng Antiox Kap',
        'AP (U/l)', 
        'CRP (mg/l)', 
        'Calcium (mmol/l)', 
        'Cholesterin  (mg/dl)',
        'Erythrozyten (Mio/µl)', 
        'Erythrozyten Senkung (mm/h)',
        'Erythrozytenverteilungsbreite (%)', 
        'GFR (ml/min)', 
        'GOT (U/l)',
        'GPT (U/l)', 
        'Gamma GT (U/l)', 
        'Glucose im Serum  (mg/dl)',
        'HDL Cholesterin  (mg/dl)', 
        'Hamatokrit (%)', 
        'Hamoglobin (g/dl)',
        'Harnsaure (mg/dl)', 
        'Harnstoff (mg/dl)', 
        'HbA1c (%)',
        'HbA1c (mmol/mol)', 
        'INR ', 
        'Insulin (mIU/l )', 
        'Interleukin 10 (pg/l)',
        'Interleukin 6 (ng/l)', 
        'Kalium  (mmol/l)', 
        'Kreatinin (mg/dl)',
        'LDL Cholesterin  (mg/dl)', 
        'LDL_HDL_Quotient', 
        'Leukozyten (Tsd./µl)',
        'Lipidperoxide im Plasma', 
        'MCH (pg)', 
        'MCHC (g/dl)', 
        'MCV (fl)',
        'MPV (fl)', 
        'Magnesium (mmol/l)', 
        'Natrium  (mmol/l)',
        'Non HDL Cholesterin  (mg/dl)', 
        'PTT (part. Thromboplastinzeit) (sec)',
        'P_LCR (%)', 
        'Quick (%)', 
        'TNF alpha (pg/ml)', 
        'TSH (mE/l)',
        'Thrombozyten (Tsd./µl)', 
        'Thrombozytenverteilungsbreite (fl)',
        'Triglyceride (mg/dl)'
        ],
        [
        'ACL Lipid-soluble Antiox Cap (µmol/l)',  # Assuming "Kap" refers to capacity
        'ACU Urate-independent Antiox Cap (µmol/l)', 
        'AP (U/l)',  # Alkaline Phosphatase, assuming context
        'CRP (mg/l)',  # C-reactive protein
        'Calcium (mmol/l)', 
        'Total Cholesterol (mg/dl)', 
        'Erythrocytes (Mio/µl)',  # Mio/µl to Million cells per microliter
        'ESR (mm/h)',
        'RDW (%)', 
        'GFR (ml/min)',  # Glomerular Filtration Rate
        'GOT (U/l)',  # Aspartate Aminotransferase
        'GPT (U/l)',  # Alanine Aminotransferase
        'Gamma GT (U/l)',  # Gamma-Glutamyl Transferase
        'Serum Glucose (mg/dl)', 
        'HDL-C (mg/dl)', 
        'Hematocrit (%)', 
        'Hemoglobin (g/dl)', 
        'Uric Acid (mg/dl)', 
        'Urea (mg/dl)', 
        'HbA1c (%)', 
        'HbA1c (mmol/mol)', 
        'INR',  # International Normalized Ratio
        'Insulin (mIU/l)', 
        'Interleukin 10 (pg/l)', 
        'Interleukin 6 (ng/l)', 
        'Potassium (mmol/l)', 
        'Creatinine (mg/dl)', 
        'LDL-C (mg/dl)', 
        'LDL/HDL (ratio)', 
        'Leukocytes (Tsd./µl)',  # Thousand cells per microliter
        'Plasma Lipid Peroxides (µmol/l)', 
        'MCH (pg)',  # Mean Corpuscular Hemoglobin
        'MCHC (g/dl)',  # Mean Corpuscular Hemoglobin Concentration
        'MCV (fl)',  # Mean Corpuscular Volume
        'MPV (fl)',  # Mean Platelet Volume
        'Magnesium (mmol/l)', 
        'Sodium (mmol/l)', 
        'Non-HDL-C (mg/dl)', 
        'PTT (sec)',  # Partial Thromboplastin Time
        'P-LCR (%)',  # Platelet Larger Cell Ratio
        'Quick (%)',  # Prothrombin Time Percentage
        'TNF alpha (pg/ml)',  # Tumor Necrosis Factor alpha
        'TSH (mE/l)',  # Thyroid-Stimulating Hormone
        'Platelets (Tsd./µl)',  # Thousand cells per microliter
        'PDW (fl)', 
        'TG (mg/dl)'
]))

CONVERSION_FACTOR_TO_SI = {
    'Total Cholesterol (mg/dl)': {'factor': 0.02586, 'target_unit': 'mmol/l'},
    'Serum Glucose (mg/dl)': {'factor': 0.0555, 'target_unit': 'mmol/l'},
    'Uric Acid (mg/dl)': {'factor': 59.48, 'target_unit': 'µmol/l'},
    'Urea (mg/dl)': {'factor': 0.1665, 'target_unit': 'mmol/l'},
    'Creatinine (mg/dl)': {'factor': 88.42, 'target_unit': 'µmol/l'},
    'TG (mg/dl)': {'factor': 0.01129, 'target_unit': 'mmol/l'},
    'HDL-C (mg/dl)': {'factor': 0.02586, 'target_unit': 'mmol/l'},
    'LDL-C (mg/dl)': {'factor': 0.02586, 'target_unit': 'mmol/l'},
    'Non-HDL-C (mg/dl)': {'factor': 0.02586, 'target_unit': 'mmol/l'}, 
}

CATEGORY_PARAM = [
    ("antioxydative", "ACL Lipid-soluble Antiox Cap (µmol/l)"),
    ("antioxydative", "ACU Urate-independent Antiox Cap (µmol/l)"),
    ("antioxydative", "Plasma Lipid Peroxides (µmol/l)"),
    ("blood cells", "Erythrocytes (Mio/µl)"),
    ("blood cells", "Hematocrit (%)"),
    ("blood cells", "Hemoglobin (g/dl)"),
    ("blood cells", "Leukocytes (Tsd./µl)"),
    ("blood cells", "MCH (pg)"),
    ("blood cells", "MCHC (g/dl)"),
    ("blood cells", "MCV (fl)"),
    ("blood cells", "MPV (fl)"),
    ("blood cells", "P-LCR (%)"),
    ("blood cells", "PDW (fl)"),
    ("blood cells", "Platelets (Tsd./µl)"),
    ("blood cells", "RDW (%)"),
    ("coagulation", "INR"),
    ("coagulation", "PTT (sec)"),
    ("coagulation", "Quick (%)"),
    ("electrolytes", "Calcium (mmol/l)"),
    ("electrolytes", "Magnesium (mmol/l)"),
    ("electrolytes", "Potassium (mmol/l)"),
    ("electrolytes", "Sodium (mmol/l)"),
    ("inflammatory", "CRP (mg/l)"),
    ("inflammatory", "ESR (mm/h)"),
    ("inflammatory", "Interleukin 6 (ng/l)"),
    ("inflammatory", "TNF alpha (pg/ml)"),
    ("kidney", "Creatinine (µmol/l)"),
    ("kidney", "GFR (ml/min)"),
    ("kidney", "Urea (mmol/l)"),
    ("kidney", "Uric Acid (µmol/l)"),
    ("liver", "AP (U/l)"),
    ("liver", "GOT (U/l)"),
    ("liver", "GPT (U/l)"),
    ("liver", "Gamma GT (U/l)"),
    ("metabolic", "HDL-C (mmol/l)"),
    ("metabolic", "HbA1c (%)"),
    ("metabolic", "HbA1c (mmol/mol)"),
    ("metabolic", "Insulin (mIU/l)"),
    ("metabolic", "LDL-C (mmol/l)"),
    ("metabolic", "LDL/HDL (ratio)"),
    ("metabolic", "Non-HDL-C (mmol/l)"),
    ("metabolic", "Serum Glucose (mmol/l)"),
    ("metabolic", "TG (mmol/l)"),
    ("metabolic", "Total Cholesterol (mmol/l)"),
    ("thyroid", "TSH (mE/l)")
]
PARAM_CATEGORY = {param: category for category, param in CATEGORY_PARAM}

# Création du dictionnaire