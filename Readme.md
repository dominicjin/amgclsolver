# AMGCL Solver for OpenFOAM

这是一个基于 [AMGCL](https://github.com/ddemidov/amgcl)库的OpenFOAM求解器，提供高性能代数多重网格（Algebraic Multigrid）求解器选项。


## 1. 下载源码

```bash
# 下载 amgcl 核心库
git clone https://github.com/ddemidov/amgcl.git

# 下载 amgclSolver 接口代码
git clone https://gitee.com/dominicjin/amgclsolver.git
```

## 2. 编译配置
进入`amgclsolver`目录，修改 `Make` 文件夹下的配置文件

### 修改Make/files
制定编译输出路径
``` c++
amgclSolver.C

LIB = $(FOAM_USER_LIBBIN)/libAMGCLFoam
```

### 修改Make/options
设置`AMGCL`路径以及`MPI`依赖，请将`AMGCL_ROOT`设置为你实际下载的路径，`MPI_ARCH_PATH`为`OPENFOAM`初始化后`MPI`路径，如果`OPENMPI`已经在环境变量中可以省略 `-I$(MPI_ARCH_PATH)/include` 和 `-L...` 相关行
``` C++
EXE_INC = \
    -I$(LIB_SRC)/finiteVolume/lnInclude \
    -I$(LIB_SRC)/fileFormats/lnInclude \
    -I$(LIB_SRC)/surfMesh/lnInclude \
    -I$(LIB_SRC)/meshTools/lnInclude \
    -I$(LIB_SRC)/Pstream/mpi/lnInclude \
    -I${MPI_ARCH_PATH}/include \
    -I$(AMGCL_ROOT) 

LIB_LIBS = \
    -lfiniteVolume \
    -lfileFormats \
    -lsurfMesh \
    -lmeshTools \
    -L${MPI_ARCH_PATH}/lib \
    -lmpi_cxx \
    -lmpi
```

### 编译
设置OpenFOAM环境变量后，在`amgclsolver`目录运行
``` bash
wmake libso
```

## 3.使用方法
### controlDict设置
在文件末尾添加编译路径

``` C++
libs
(
    "$(FOAM_USER_LIBBIN)/libAMGCLFoam.so"
);
```

### fvSolution设置
``` C++
p
{
    // --------------------------------------------------------
    // 核心求解器设置
    // --------------------------------------------------------
    solver          AMGCLSolver;            // [必须]
    
    // 粗化策略: smoothed_aggregation (推荐) / aggregation
    coarsening      smoothed_aggregation;   
    
    // 松弛方法: spai0 (推荐) / spai1 / ilu0 / gauss_seidel / chebyshev
    relaxation      spai0;                  
    
    // 底层求解器: cg (推荐对称) / bicgstab (推荐非对称) / gmres / lgmres
    amgclSolver     cg;                     

    // --------------------------------------------------------
    // 设置收敛标准
    // --------------------------------------------------------
    tolerance       1e-08;
    relTol          0.0;
    maxIter         100;    // 默认 1000

    // --------------------------------------------------------
    // 性能优化参数
    // --------------------------------------------------------
    
    // AMG 最粗网格限制 (推荐: 3000)
    coarse_enough   3000;   

    // 是否允许 AMG 重建网格层级 (默认: true)
    allowRebuild    true;   

    /** 
     * 矩阵更新频率 (默认: 1)  
     * 当updateFreq >= 2 时需在 allowRebuild 为 true 时生效。
     * 
     * 作用：
     * 在矩阵系数变化不大时（如 PISO 内循环，相邻时间步），复用预调节器以加速计算。
     * 
     * 建议：
     * - PISO 循环：可设置为内循环次数。
     * - 若矩阵系数变化小：可设置为 5-6，性能提升约 10-15%。
     * - 可设置为更大的值，但性能提升有明显边际效应
     */
    updateFreq      1;      
}
```


