from scipy.stats import pearsonr
import numpy as np
import pandas as pd
import os


def load_or_convert_data(csv_file, parquet_file):
    """Load data from Parquet if exists, otherwise read from CSV and convert to Parquet."""
    try:
        if os.path.exists(parquet_file):
            print(f"Loading file from {parquet_file}...")
            data = pd.read_parquet(parquet_file)
            print("Loaded file from parquet success.")
        else:
            print(f"Parquet file not found, reading file from {csv_file} and converting to parquet...")
            data = pd.read_csv(csv_file)
            print("Read file from CSV success.")

            # 将数据保存为Parquet格式
            data.to_parquet(parquet_file)
            print(f"Converted and saved GENO to {parquet_file}.")

        # 检查数据是否为空
        if data.empty:
            print("Warning: Loaded data is empty.")
            return None

        return data

    except Exception as e:
        print(f"Error loading or converting data: {e}")
        raise


def cor_cal(label_array, datas, pheno_name):
    cors = np.array([])
    ps = np.array([])

    print(label_array.shape)

    genos_df = datas
    genos_array = np.array(genos_df.iloc[:, 1:], dtype=float).T

    # Iterate over each row of data (representing data for each locus).
    for data in genos_array:
        # Calculate Pearson correlation coefficient and corresponding p-value between current locus data and specific
        # label subset. If the result contains NaN (invalid values), set correlation coefficient to 0.
        cor, p = pearsonr(data, label_array)
        if np.isnan(cor + p):
            cor = 0
        # print(cor, p)

        # Append absolute value of correlation coefficient and p-value to respective arrays for later analysis.
        cors = np.append(cors, np.abs(cor))
        ps = np.append(ps, p)

    # Print the average of the correlation coefficients to get an idea of overall correlation strength.
    print(np.average(cors))
    # Find indices where the correlation is both statistically significant (p-value < 0.05) and stronger than the
    # average correlation.
    result = np.where((ps < 0.05) & (cors > np.average(cors)))[0]

    # Filter correlation coefficients based on the obtained indices.
    filtered_cors = cors[result]
    # Get indices that would sort the filtered correlation coefficients in descending order.
    sorted_indices = np.argsort(filtered_cors)[::-1]
    # Use these sorted indices to get the corresponding original indices in the correct order.
    sorted_result_indices = result[sorted_indices]
    # Save these sorted result indices to a text file for later use.
    np.savetxt('HeadingDataFeatures.txt', sorted_result_indices)

    # Update the result variable and perform some index concatenation operation (exact purpose depends on context).
    result = sorted_result_indices
    # result = np.concatenate((np.array([0, 1, 2, 3, 4, 5]), result + 6))
    # print(sorted_result_indices)
    print(sorted_result_indices.shape)

    # Transpose the data frame for easier row-based indexing and filtering.Y
    # datas = datas.T
    # # Filter the data frame based on the obtained indices to keep relevant rows.
    genos_df = genos_df.T
    genos_df = genos_df.iloc[result].T
    print(genos_df.shape)
    # Save the filtered data frame to a text file without row indices.
    genos_df.to_csv(f'data/PCS_{pheno_name}.csv', index=False)


if __name__ == "__main__":
    os.chdir("/mnt/uict_data/wanghr/Maize_DL_Server")
    # Read label data from 'phenos_match.txt', set header at first row and tab as delimiter.
    # Then drop the 'ID' column, transpose the remaining data and print its shape for inspection.
    geno_file_path_csv = "data/aligned_GENO.csv"
    geno_file_path_par = "data/aligned_GENO.parquet"

    pheno_file_path_csv = "data/South_PHENO.csv"
    pheno_file_path_par = "data/South_PHENO.parquet"

    ecov_file_path_csv = "data/ECOV.csv"
    ecov_file_path_par = "data/ECOV.parquet"

    labels = load_or_convert_data(pheno_file_path_csv, pheno_file_path_par)
    print(labels.shape)

    genos = load_or_convert_data(geno_file_path_csv, geno_file_path_par)

    # test_csv = "data/GENO.csv"
    # test_par = "data/GENO.parquet"
    # genotest = load_or_convert_data(test_csv, test_par)
    # print(genos)

    labels_array = labels.to_numpy()  # 形状 (19617, 29)
    # genos_array = genos.to_numpy().T    # 形状 (19617, 98027)


    target_columns = ['yield', 'ASI', 'silking', 'anthesis']
    assert all(col in labels.columns for col in target_columns), "缺失目标列"

    yield_arr = labels['yield'].values.astype(np.float32)  # (19617,)
    asi_arr = labels['ASI'].values.astype(np.float32)
    silking_arr = labels['silking'].values.astype(np.float32)
    anthesis_arr = labels['anthesis'].values.astype(np.float32)

    cor_cal(yield_arr, genos,"yeild")
    cor_cal(asi_arr, genos, "ASI")
    cor_cal(silking_arr, genos, "silking")
    cor_cal(anthesis_arr, genos, "anthesis")
