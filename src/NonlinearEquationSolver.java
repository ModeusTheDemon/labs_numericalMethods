// lab 1

public class NonlinearEquationSolver {

    // Точность вычислений
    private static final double EPS = 1e-7;
    private static final int MAX_ITER = 1000;

    // Функция f(x)
    private static double f(double x) {
        return Math.exp(-x) - Math.pow(x - 1, 2);
    }

    // Первая производная f'(x)
    private static double df(double x) {
        return -Math.exp(-x) - 2 * (x - 1);
    }

    // Вторая производная f''(x)
    private static double d2f(double x) {
        return Math.exp(-x) - 2;
    }

    // Метод Ньютона (касательных)
    private static Double newton(double x0) {
        System.out.println("\n=== Метод Ньютона ===");
        double xPrev = x0;
        for (int i = 1; i <= MAX_ITER; i++) {
            double fx = f(xPrev);
            double dfx = df(xPrev);
            if (Math.abs(dfx) < 1e-12) {
                System.out.println("Производная близка к нулю, метод расходится.");
                return null;
            }
            double xNext = xPrev - fx / dfx;
            System.out.printf("  iter %d: x = %.7f, f(x) = %.7e%n", i, xNext, f(xNext));
            if (Math.abs(xNext - xPrev) < EPS) {
                return xNext;
            }
            xPrev = xNext;
        }
        System.out.println("Достигнуто максимальное число итераций.");
        return xPrev;
    }

    // Метод хорд (false position)
    private static Double falsePosition(double a, double b) {
        System.out.println("\n=== Метод хорд ===");
        double fa = f(a);
        double fb = f(b);
        if (fa * fb >= 0) {
            System.out.println("На концах отрезка функция одного знака.");
            return null;
        }
        double xPrev = a;
        for (int i = 1; i <= MAX_ITER; i++) {
            double x = (a * fb - b * fa) / (fb - fa);
            double fx = f(x);
            System.out.printf("  iter %d: x = %.7f, f(x) = %.7e%n", i, x, fx);
            if (Math.abs(x - xPrev) < EPS) {
                return x;
            }
            if (fa * fx < 0) {
                b = x;
                fb = fx;
            } else {
                a = x;
                fa = fx;
            }
            xPrev = x;
        }
        System.out.println("Достигнуто максимальное число итераций.");
        return xPrev;
    }

    // Метод секущих
    private static Double secant(double x0, double x1) {
        System.out.println("\n=== Метод секущих ===");
        double xPrev = x0;
        double xCurr = x1;
        double fPrev = f(xPrev);
        for (int i = 1; i <= MAX_ITER; i++) {
            double fCurr = f(xCurr);
            if (Math.abs(fCurr - fPrev) < 1e-12) {
                System.out.println("Разность значений функции слишком мала.");
                return null;
            }
            double xNext = xCurr - fCurr * (xCurr - xPrev) / (fCurr - fPrev);
            System.out.printf("  iter %d: x = %.7f, f(x) = %.7e%n", i, xNext, f(xNext));
            if (Math.abs(xNext - xCurr) < EPS) {
                return xNext;
            }
            xPrev = xCurr;
            xCurr = xNext;
            fPrev = fCurr;
        }
        System.out.println("Достигнуто максимальное число итераций.");
        return xCurr;
    }

    // Конечноразностный метод Ньютона
    private static Double finiteDiffNewton(double x0, double h) {
        System.out.println("\n=== Конечноразностный метод Ньютона ===");
        double xPrev = x0;
        for (int i = 1; i <= MAX_ITER; i++) {
            double fx = f(xPrev);
            double fxh = f(xPrev + h);
            if (Math.abs(fxh - fx) < 1e-12) {
                System.out.println("Разность значений функции слишком мала.");
                return null;
            }
            double xNext = xPrev - fx * h / (fxh - fx);
            System.out.printf("  iter %d: x = %.7f, f(x) = %.7e%n", i, xNext, f(xNext));
            if (Math.abs(xNext - xPrev) < EPS) {
                return xNext;
            }
            xPrev = xNext;
        }
        System.out.println("Достигнуто максимальное число итераций.");
        return xPrev;
    }

    // Метод Стеффенсена
    private static Double steffensen(double x0) {
        System.out.println("\n=== Метод Стеффенсена ===");
        double xPrev = x0;
        for (int i = 1; i <= MAX_ITER; i++) {
            double fx = f(xPrev);
            if (Math.abs(fx) < 1e-12) {
                return xPrev;
            }
            double fxPlus = f(xPrev + fx);
            double denom = fxPlus - fx;
            if (Math.abs(denom) < 1e-12) {
                System.out.println("Знаменатель близок к нулю.");
                return null;
            }
            double xNext = xPrev - fx * fx / denom;
            System.out.printf("  iter %d: x = %.7f, f(x) = %.7e%n", i, xNext, f(xNext));
            if (Math.abs(xNext - xPrev) < EPS) {
                return xNext;
            }
            xPrev = xNext;
        }
        System.out.println("Достигнуто максимальное число итераций.");
        return xPrev;
    }

    // Метод релаксации (простая итерация с параметром tau)
    private static Double relaxation(double x0, double tau) {
        System.out.println("\n=== Метод релаксации ===");
        double xPrev = x0;
        for (int i = 1; i <= MAX_ITER; i++) {
            double xNext = xPrev + tau * f(xPrev);
            System.out.printf("  iter %d: x = %.7f, f(x) = %.7e%n", i, xNext, f(xNext));
            if (Math.abs(xNext - xPrev) < EPS) {
                return xNext;
            }
            xPrev = xNext;
        }
        System.out.println("Достигнуто максимальное число итераций.");
        return xPrev;
    }

    // Вывод таблицы значений функции на отрезке с заданным шагом
    private static void printTable(double a, double b, double step) {
        System.out.println("Таблица значений f(x) на [" + a + ", " + b + "] с шагом " + step + ":");
        for (double x = a; x <= b + step/2; x += step) {
            System.out.printf("  x = %.1f, f(x) = %.7f%n", x, f(x));
        }
    }

    public static void main(String[] args) {
        double left = 1.0;
        double right = 2.0;

        // Вывод таблицы значений
        printTable(left, right, 0.1);
        System.out.println();

        // Вызов методов
        Double rootNewton = newton(left);
        System.out.println("Найденный корень (Ньютон): " + String.format("%.7f", rootNewton));

        Double rootFalsePos = falsePosition(left, right);
        System.out.println("Найденный корень (хорды): " + String.format("%.7f", rootFalsePos));

        Double rootSecant = secant(left, right);
        System.out.println("Найденный корень (секущие): " + String.format("%.7f", rootSecant));

        Double rootFiniteDiff = finiteDiffNewton(left, 0.001);
        System.out.println("Найденный корень (кон.-разн. Ньютон): " + String.format("%.7f", rootFiniteDiff));

        Double rootSteffensen = steffensen(left);
        System.out.println("Найденный корень (Стеффенсен): " + String.format("%.7f", rootSteffensen));

        // Параметр tau подобран для сходимости (например, 0.5)
        Double rootRelax = relaxation(left, 0.5);
        System.out.println("Найденный корень (релаксация): " + String.format("%.7f", rootRelax));
    }
}