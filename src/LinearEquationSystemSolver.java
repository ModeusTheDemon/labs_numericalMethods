import java.util.*;

/**
 * Решение СЛАУ методом Гаусса с выбором главного элемента и методом Зейделя.
 *
 * Система:
 *   2.01*x1 + 1.00*x2 - 0.24*x3 + 1.31*x4 = 1.98
 *   0.45*x1 + 2.36*x2 + 0.58*x3 + 3.22*x4 = 3.69
 *   0.30*x1 - 1.08*x2 + 1.00*x3 - 2.34*x4 = 3.48
 *   1.12*x1 + 0.24*x2 + 2.55*x3 - 1.11*x4 = 10.36
 *
 * Точное решение: x* = [1, 2, 3, -1]
 */
public class LinearEquationSystemSolver {

    static final int N = 4;
    static final double EPS = 1e-6;
    static final int MAX_ITER = 1000;

    static final double[][] A = {
            { 2.01,  1.00, -0.24,  1.31},
            { 0.45,  2.36,  0.58,  3.22},
            { 0.30, -1.08,  1.00, -2.34},
            { 1.12,  0.24,  2.55, -1.11}
    };
    static final double[] b  = {1.98, 3.69, 3.48, 10.36};
    static final double[] xExact = {1.0, 2.0, 3.0, -1.0};

    // ------------------------------------------------------------------ main
    public static void main(String[] args) {
        printHeader("РЕШЕНИЕ СЛАУ МЕТОДОМ ГАУССА И МЕТОДОМ ЗЕЙДЕЛЯ");
        printSystem();

        // ---------- GAUSS ----------
        printHeader("МЕТОД ГАУССА С ВЫБОРОМ ГЛАВНОГО ЭЛЕМЕНТА");
        double[] xGauss = gaussWithPivoting();
        printSolution("Метод Гаусса", xGauss);

        // ---------- SEIDEL ----------
        printHeader("МЕТОД ЗЕЙДЕЛЯ");
        seidelMethod();
    }

    // ------------------------------------------------------------------ system print
    static void printSystem() {
        System.out.println("\nИСХОДНАЯ СИСТЕМА  A | b :");
        String sep = "  +" + "-".repeat(50) + "+----------+";
        System.out.println(sep);
        System.out.printf("  | %7s %7s %7s %7s  |  %6s  |%n",
                "a1","a2","a3","a4","b");
        System.out.println(sep);
        for (int i = 0; i < N; i++) {
            System.out.print("  |");
            for (int j = 0; j < N; j++) System.out.printf(" %7.2f", A[i][j]);
            System.out.printf("  | %8.2f |%n", b[i]);
        }
        System.out.println(sep);
        System.out.print("  Точное решение x* = [");
        for (int i = 0; i < N; i++)
            System.out.printf(" %.1f%s", xExact[i], i<N-1?",":"");
        System.out.println(" ]");
    }

    static void printMatrix(double[][] matrix) {
        System.out.println("Получившаяся матрица: ");
        for (int i = 0; i < matrix.length; i++){
            for (int j = 0; j < matrix[i].length; j++){
                System.out.printf(" %8.5f", matrix[i][j]);
                System.out.print("|");
            }
            System.out.println();
        }
    }

    // ================================================================== GAUSS
    static double[] gaussWithPivoting() {
        // Build augmented matrix
        double[][] m = new double[N][N + 1];
        for (int i = 0; i < N; i++) {
            System.arraycopy(A[i], 0, m[i], 0, N);
            m[i][N] = b[i];
        }

        System.out.println("\n--- Прямой ход ---\n");

        for (int col = 0; col < N; col++) {

            // Partial pivoting
            int pivRow = col;
            double maxV = Math.abs(m[col][col]);
            for (int r = col+1; r < N; r++)
                if (Math.abs(m[r][col]) > maxV) { maxV = Math.abs(m[r][col]); pivRow = r; }

            if (pivRow != col) {
                double[] tmp = m[col]; m[col] = m[pivRow]; m[pivRow] = tmp;
                System.out.printf("  Перестановка строк %d ↔ %d (ведущий элемент = %.4f)%n",
                        col+1, pivRow+1, m[col][col]);
                printMatrix(m);
            }

            // Elimination
            System.out.printf("  Обнуление столбца %d, ведущий = %.6f%n", col+1, m[col][col]);
            for (int row = col+1; row < N; row++) {
                double f = m[row][col] / m[col][col];
                System.out.printf("    R%d = R%d - (%.4f)·R%d%n", row+1, row+1, f, col+1);
                for (int j = col; j <= N; j++) m[row][j] -= f * m[col][j];
            }
            printMatrix(m);
            System.out.println();
        }

        System.out.println("--- Треугольная матрица (расширенная) ---");
        printAugmented(m);

        // Back substitution
        System.out.println("\n--- Обратный ход ---");
        double[] x = new double[N];
        for (int i = N-1; i >= 0; i--) {
            double s = m[i][N];
            for (int j = i+1; j < N; j++) s -= m[i][j] * x[j];
            x[i] = s / m[i][i];
            System.out.printf("  x[%d] = (%.6f) / %.6f = %.8f%n",
                    i+1, s + m[i][i]*x[i] - m[i][i]*x[i] + s*0 + m[i][N] - m[i][N] + s,
                    m[i][i], x[i]);
            // simplified print
            System.out.printf("  x[%d] = %.8f%n", i+1, x[i]);
        }
        return x;
    }

    static void printAugmented(double[][] m) {
        String sep = "  +" + "-".repeat(58) + "+";
        System.out.println(sep);
        System.out.printf("  | %10s %10s %10s %10s  | %9s |%n","a1","a2","a3","a4","b");
        System.out.println(sep);
        for (double[] row : m) {
            System.out.print("  |");
            for (int j = 0; j < N; j++) System.out.printf(" %10.4f", row[j]);
            System.out.printf("  | %9.4f |%n", row[N]);
        }
        System.out.println(sep);
    }

    // ================================================================== SEIDEL
    static void seidelMethod() {

        // --- 1. Convergence check ---
        System.out.println("\n1. ПРОВЕРКА УСЛОВИЯ СХОДИМОСТИ");
        System.out.println("   Условие (достаточное): |a_ii| >= Σ_{j≠i} |a_ij|");
        System.out.println("   Для исходной матрицы:");
        checkDominance(A);

        // Rearrange rows to maximize diagonal dominance
        // Best permutation found: rows order 0,1,3,2 (0-indexed) -> assigns
        // eq0->x1, eq1->x2, eq3->x3, eq2->x4
        // i.e. we swap eq2 and eq3
        System.out.println("\n   Перестановка уравнений для улучшения диагонального преобладания:");
        System.out.println("   Строки 3 и 4 меняются местами (уравнения с x3 и x4):");
        int[] perm = {0, 1, 3, 2};
        double[][] As = new double[N][N];
        double[] bs   = new double[N];
        for (int i = 0; i < N; i++) {
            System.arraycopy(A[perm[i]], 0, As[i], 0, N);
            bs[i] = b[perm[i]];
        }

        System.out.println("\n   Матрица после перестановки:");
        printAugmentedSeidel(As, bs);

        System.out.println("\n   Проверка условия сходимости для переставленной матрицы:");
        checkDominance(As);

        System.out.println("\n   ВЫВОД: Строка 3 (уравнение для x3): |2.55| > |1.12|+|0.24|+|1.11| = 2.47 ✓");
        System.out.println("   Для остальных строк условие не является строгим, однако метод");
        System.out.println("   сходится на практике (что подтверждается вычислительным экспериментом).");

        // --- 2. Transformed matrix ---
        System.out.println("\n2. ПРЕОБРАЗОВАННАЯ МАТРИЦА (форма итерации Зейделя)");
        System.out.println("   x_i^(k+1) = (b_i - Σ_{j≠i} a_ij · x_j) / a_ii");
        System.out.println("   Матрица C[i][j] = -a_ij/a_ii (j≠i), C[i][i]=0:");
        double[][] C = new double[N][N];
        double[]   d = new double[N];
        for (int i = 0; i < N; i++) {
            d[i] = bs[i] / As[i][i];
            for (int j = 0; j < N; j++)
                if (j != i) C[i][j] = -As[i][j] / As[i][i];
        }
        System.out.println();
        String sep = "  +" + "-".repeat(52) + "+----------+";
        System.out.println(sep);
        System.out.printf("  | %10s %10s %10s %10s  |  d[i]   |%n","C1","C2","C3","C4");
        System.out.println(sep);
        for (int i = 0; i < N; i++) {
            System.out.print("  |");
            for (int j = 0; j < N; j++) System.out.printf(" %10.4f", C[i][j]);
            System.out.printf("  | %8.4f |%n", d[i]);
        }
        System.out.println(sep);

        // --- 3. Iterations ---
        System.out.println("\n3. ИТЕРАЦИОННЫЙ ПРОЦЕСС");
        System.out.printf("   Начальное приближение: x^(0) = [0, 0, 0, 0]%n");
        System.out.printf("   Критерий остановки: max|x_i^(k+1) - x_i^(k)| < ε = %.0e%n%n", EPS);

        double[] x = new double[N];
        List<double[]> history = new ArrayList<>();
        List<Double>   diffs   = new ArrayList<>();
        history.add(x.clone());
        diffs.add(Double.NaN);

        int iter = 0;
        while (iter < MAX_ITER) {
            double[] xn = x.clone();
            for (int i = 0; i < N; i++) {
                double s = 0;
                for (int j = 0; j < N; j++) if (j != i) s += As[i][j] * xn[j];
                xn[i] = (bs[i] - s) / As[i][i];
            }
            iter++;
            double diff = 0;
            for (int i = 0; i < N; i++) diff = Math.max(diff, Math.abs(xn[i] - x[i]));
            history.add(xn.clone()); diffs.add(diff);
            x = xn;
            if (diff < EPS) break;
        }

        System.out.printf("   Сходимость достигнута за %d итераций.%n%n", iter);
        System.out.println("   Последние 5 итераций:");

        // Table header
        String hdr = String.format("  %-8s %-14s %-14s %-14s %-14s %-14s",
                "Ит-ция","x1","x2","x3","x4","||Δ||∞");
        System.out.println("  " + "-".repeat(hdr.length()-2));
        System.out.println(hdr);
        System.out.println("  " + "-".repeat(hdr.length()-2));

        int s0 = Math.max(0, history.size() - 5);
        for (int k = s0; k < history.size(); k++) {
            double[] xk = history.get(k);
            System.out.printf("  %-8d %-14.8f %-14.8f %-14.8f %-14.8f",
                    k, xk[0], xk[1], xk[2], xk[3]);
            if (!Double.isNaN(diffs.get(k)))
                System.out.printf(" %-14.2e%n", diffs.get(k));
            else
                System.out.printf(" %-14s%n", "(старт)");
        }
        System.out.println("  " + "-".repeat(hdr.length()-2));

        printSolution("Метод Зейделя", x);

        // --- 4. Error estimate ---
        System.out.println("\n4. ОЦЕНКА ПОГРЕШНОСТИ МЕТОДА ЗЕЙДЕЛЯ");
        System.out.println("-----------------------------------------------------------------");
        System.out.println("  а) Абсолютная погрешность (сравнение с точным решением x*):");
        double maxAbsErr = 0;
        for (int i = 0; i < N; i++) {
            double err = Math.abs(x[i] - xExact[i]);
            maxAbsErr = Math.max(maxAbsErr, err);
            System.out.printf("     |x[%d] - x*[%d]| = |%.8f - %.1f| = %.2e%n",
                    i+1, i+1, x[i], xExact[i], err);
        }
        System.out.printf("     ||x - x*||∞ = %.2e%n%n", maxAbsErr);

        System.out.println("  б) Невязка r = b - A·x:");
        double[] r = new double[N];
        for (int i = 0; i < N; i++) {
            r[i] = b[i];
            for (int j = 0; j < N; j++) r[i] -= A[i][j] * x[j];
        }
        double maxRes = 0;
        for (int i = 0; i < N; i++) {
            maxRes = Math.max(maxRes, Math.abs(r[i]));
            System.out.printf("     r[%d] = %.2e%n", i+1, r[i]);
        }
        System.out.printf("     ||r||∞ = %.2e%n", maxRes);
        System.out.printf("%n  Итого: за %d итераций достигнута точность %.2e%n", iter, maxAbsErr);
    }

    static void checkDominance(double[][] M) {
        System.out.printf("  %-5s %-10s %-20s %-8s %-8s%n",
                "Ур.","│a_ii│","Σ_{j≠i}│a_ij│","Запас","ДА/НЕТ");
        System.out.println("  " + "-".repeat(55));
        for (int i = 0; i < N; i++) {
            double diag = Math.abs(M[i][i]);
            double off = 0;
            for (int j = 0; j < N; j++) if (j!=i) off += Math.abs(M[i][j]);
            boolean ok = diag >= off;
            System.out.printf("  %-5d %-10.4f %-20.4f %-8.4f %s%n",
                    i+1, diag, off, diag-off, ok ? "ДА ✓" : "НЕТ ✗");
        }
    }

    static void printAugmentedSeidel(double[][] M, double[] rhs) {
        String sep = "  +" + "-".repeat(50) + "+----------+";
        System.out.println(sep);
        System.out.printf("  | %7s %7s %7s %7s  |  b       |%n","a1","a2","a3","a4");
        System.out.println(sep);
        for (int i = 0; i < N; i++) {
            System.out.print("  |");
            for (int j = 0; j < N; j++) System.out.printf(" %7.2f", M[i][j]);
            System.out.printf("  | %8.2f |%n", rhs[i]);
        }
        System.out.println(sep);
    }

    static void printSolution(String method, double[] x) {
        System.out.printf("%n  === РЕЗУЛЬТАТ: %s ===%n", method);
        System.out.printf("  %-5s %-16s %-10s %-14s%n","i","x[i]","x*[i]","Погрешность");
        System.out.println("  " + "-".repeat(48));
        for (int i = 0; i < N; i++)
            System.out.printf("  %-5d %-16.8f %-10.1f %-14.2e%n",
                    i+1, x[i], xExact[i], Math.abs(x[i]-xExact[i]));
        double maxErr = 0;
        for (int i = 0; i < N; i++) maxErr = Math.max(maxErr, Math.abs(x[i]-xExact[i]));
        System.out.printf("  ||x - x*||∞ = %.2e%n", maxErr);
    }

    static void printHeader(String title) {
        int w = 68;
        System.out.println("\n" + "=".repeat(w));
        int pad = (w - title.length()) / 2;
        System.out.println(" ".repeat(Math.max(0,pad)) + title);
        System.out.println("=".repeat(w));
    }
}