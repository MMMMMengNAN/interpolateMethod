#include <iostream>
#include <cmath>
#include <algorithm>
#include <stdexcept>

class CubicSpline {
public:
    enum BoundaryType {
        NATURAL,    // 自然边界 (二阶导数为0)
        CLAMPED     // 固定斜率 (指定端点一阶导数)
    };

    // 构造函数：接受数据点和边界条件
    CubicSpline(const double* x, const double* y, int n, 
                BoundaryType type = NATURAL,
                double left_slope = 0.0, 
                double right_slope = 0.0) 
        : n_(n), boundary_type_(type) {
        
        // 验证输入
        if (n < 2) throw std::invalid_argument("At least two points required");
        
        // 分配内存
        x_ = new double[n];
        y_ = new double[n];
        a_ = new double[n];
        b_ = new double[n];
        c_ = new double[n];
        d_ = new double[n];
        h_ = new double[n-1];
        
        // 复制数据
        std::copy(x, x + n, x_);
        std::copy(y, y + n, y_);
        std::copy(y, y + n, a_);  // a_i = y_i
        
        // 计算步长 h_i = x_{i+1} - x_i
        for (int i = 0; i < n-1; ++i) {
            h_[i] = x_[i+1] - x_[i];
            if (h_[i] <= 0) throw std::invalid_argument("x must be strictly increasing");
        }
        
        // 创建三对角方程组
        double* diag = new double[n];     // 主对角线
        double* lower = new double[n-1];  // 下对角线
        double* upper = new double[n-1];  // 上对角线
        double* v = new double[n];        // 右侧向量
        
        // 初始化为零
        std::fill_n(diag, n, 0.0);
        std::fill_n(lower, n-1, 0.0);
        std::fill_n(upper, n-1, 0.0);
        std::fill_n(v, n, 0.0);
        
        // 填充内部方程 (i = 1 到 n-2)
        for (int i = 1; i < n-1; ++i) {
            lower[i-1] = h_[i-1];
            diag[i] = 2.0 * (h_[i-1] + h_[i]);
            upper[i] = h_[i];
            v[i] = 3.0 * ((a_[i+1] - a_[i])/h_[i] - (a_[i] - a_[i-1])/h_[i-1]);
        }
        
        // 处理边界条件
        if (boundary_type_ == NATURAL) {
            // 自然边界
            diag[0] = 1.0;
            upper[0] = 0.0;
            v[0] = 0.0;
            
            diag[n-1] = 1.0;
            lower[n-2] = 0.0;
            v[n-1] = 0.0;
        } else {
            // 固定斜率边界
            diag[0] = 2.0 * h_[0];
            upper[0] = h_[0];
            v[0] = 3.0 * ((a_[1] - a_[0])/h_[0] - left_slope);
            
            diag[n-1] = 2.0 * h_[n-2];
            lower[n-2] = h_[n-2];
            v[n-1] = 3.0 * (right_slope - (a_[n-1] - a_[n-2])/h_[n-2]);
        }
        
        // 解三对角方程组求 c (二阶导数)
        solveTridiagonal(diag, lower, upper, v, c_, n);
        
        // 计算系数 b 和 d
        for (int i = 0; i < n-1; ++i) {
            b_[i] = (a_[i+1] - a_[i])/h_[i] - h_[i]*(2*c_[i] + c_[i+1])/3.0;
            d_[i] = (c_[i+1] - c_[i])/(3.0 * h_[i]);
        }
        
        // 清理临时数组
        delete[] diag;
        delete[] lower;
        delete[] upper;
        delete[] v;
    }
    
    // 析构函数：释放所有内存
    ~CubicSpline() {
        delete[] x_;
        delete[] y_;
        delete[] a_;
        delete[] b_;
        delete[] c_;
        delete[] d_;
        delete[] h_;
    }
    
    // 批量计算：输入x数组，输出y数组
    void evaluate(const double* x_in, double* y_out, int size) const {
        for (int i = 0; i < size; ++i) {
            y_out[i] = evaluateSingle(x_in[i]);
        }
    }
    
    // 单点计算
    double evaluateSingle(double x) const {
        // 检查边界
        if (x < x_[0] || x > x_[n_-1]) {
            throw std::out_of_range("x outside interpolation range");
        }
        
        // 二分查找定位区间
        int left = 0, right = n_-1;
        while (right - left > 1) {
            int mid = (left + right) / 2;
            if (x >= x_[mid]) {
                left = mid;
            } else {
                right = mid;
            }
        }
        
        // 处理最后一个点
        int idx = (left == n_-1) ? n_-2 : left;
        
        // 计算相对偏移
        double dx = x - x_[idx];
        
        // 样条公式: S(x) = a + b*dx + c*dx² + d*dx³
        return a_[idx] + b_[idx]*dx + c_[idx]*dx*dx + d_[idx]*dx*dx*dx;
    }

private:
    // 追赶法求解三对角方程组
    void solveTridiagonal(const double* diag, const double* lower, 
                          const double* upper, const double* rhs,
                          double* solution, int n) {
        double* c_prime = new double[n];
        double* d_prime = new double[n];
        
        // 前向消元
        c_prime[0] = upper[0] / diag[0];
        d_prime[0] = rhs[0] / diag[0];
        
        for (int i = 1; i < n; ++i) {
            double denominator = diag[i];
            if (i < n-1) denominator -= lower[i-1] * c_prime[i-1];
            
            if (i < n-1) {
                c_prime[i] = upper[i] / denominator;
            }
            d_prime[i] = (rhs[i] - lower[i-1] * d_prime[i-1]) / denominator;
        }
        
        // 回代
        solution[n-1] = d_prime[n-1];
        for (int i = n-2; i >= 0; --i) {
            solution[i] = d_prime[i] - c_prime[i] * solution[i+1];
        }
        
        delete[] c_prime;
        delete[] d_prime;
    }

private:
    int n_;              // 数据点数量
    double* x_ = nullptr; // 原始x坐标
    double* y_ = nullptr; // 原始y坐标
    double* a_ = nullptr; // 常数项系数
    double* b_ = nullptr; // 线性项系数
    double* c_ = nullptr; // 二次项系数
    double* d_ = nullptr; // 三次项系数
    double* h_ = nullptr; // 步长数组
    BoundaryType boundary_type_; // 边界条件类型
};

// 示例用法
int main() {
    try {
        // 原始数据点
        double x[] = {0.0, 0.0075, 0.18/12, 0.36/8, 0.5/4, 0.72/2, 0.9/1.1, 1};
        double y[] = {0.0, 0.06,   0.18,     0.36,   0.50,  0.72,   0.9,     1};
        int n = sizeof(x)/sizeof(x[0]);
        
        // 创建样条 (自然边界)
        CubicSpline spline(x, y, n, CubicSpline::NATURAL);
        
        // 创建查询点 (不同尺寸)
        double query_x[1000] = {0};
        for(int i = 0; i< 1000;i++)
        {
            query_x[i] = double(i) / 999;
        }
        int query_size = sizeof(query_x)/sizeof(query_x[0]);
        double* result_y = new double[query_size];
        
        // 批量计算
        spline.evaluate(query_x, result_y, query_size);
        
        // 输出结果
        std::cout << "Cubic Spline Interpolation Results x:\n";
        for (int i = 0; i < query_size; ++i) 
        {
            std::cout <<  query_x[i] << " ";
        }
        std::cout << "\n Cubic Spline Interpolation Results y:\n";
        for (int i = 0; i < query_size; ++i) 
        {
            std::cout <<  result_y[i] << " ";
        }
        std::cout <<std::endl;
        
        // 单点计算示例
        double test_x = 2.5;
        double test_y = spline.evaluateSingle(test_x);
        std::cout << "\nSingle point test: x = " << test_x << " => y = " << test_y << "\n";
        
        delete[] result_y;
        
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
    
    return 0;
}