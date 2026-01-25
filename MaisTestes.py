from CaioAugustoDePaiva import solve_cst_case
import matplotlib.pyplot as plt

if __name__ == "__main__":
    print("Estudo de Convergencia com mais elementos")
    print("-" * 85)
    results = []
    
    results.append(solve_cst_case("4 Triangulos", "auto", 2, 1))
    results.append(solve_cst_case("8 Triangulos", "auto", 2, 2))
    results.append(solve_cst_case("16 Triangulos", "auto", 4, 2))
    results.append(solve_cst_case("32 Triangulos", "auto", 4, 4))
    results.append(solve_cst_case("64 Triangulos", "auto", 8, 4))
    results.append(solve_cst_case("128 Triangulos", "auto", 8, 8))

    print("\n" + "="*85)
    print(f"{'TABELA DE CONVERGENCIA':^85}")
    print("="*85)
    print(f"{'MALHA':<25} | {'NOS':<5} | {'ELEMS':<5} | {'MAX DESLOCAMENTO VERTICAL (m)':<18} | {'MAX Tensao Normal (Pa)':<18}")
    print("-" * 85)
    for r in results:
        print(f"{r['desc']:<25} | {r['nodes']:<5} | {r['elems']:<5} | {r['maxDeslocamentoVertical']:<18.4e}            | {r['maxTensaoNormal']:<18.2e}")
    print("-" * 85)
    
    num_elems = [r['elems'] for r in results]
    max_desl = [r['maxDeslocamentoVertical'] * 1e6 for r in results] 
    max_tens = [r['maxTensaoNormal'] / 1e3 for r in results] 
    
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

    ax1.plot(num_elems, max_desl, 'o-b', linewidth=2, markersize=8)
    ax1.set_xlabel('Numero de Elementos', fontsize=12)
    ax1.set_ylabel('Deslocamento Vertical Maximo', fontsize=12)
    ax1.set_title('Convergencia do Deslocamento Vertical', fontsize=14, fontweight='bold')
    ax1.grid(True, alpha=0.3)
    ax1.set_xlim(0, max(num_elems) + 5)

    ax2.plot(num_elems, max_tens, 's-r', linewidth=2, markersize=8)
    ax2.set_xlabel('Numero de Elementos', fontsize=12)
    ax2.set_ylabel('Tensao Normal Maxima ', fontsize=12)
    ax2.set_title('Convergencia da Tensao Normal em X', fontsize=14, fontweight='bold')
    ax2.grid(True, alpha=0.3)
    ax2.set_xlim(0, max(num_elems) + 5)
    
    plt.tight_layout()
    
    plt.savefig('c:/Users/capra/OneDrive/Desktop/Introducao A elementos Finitos/Elementos-Finitos-Trabalho-2-/grafico_convergencia.png', dpi=300, bbox_inches='tight')
    print("\nGrafico salvo como: grafico_convergencia.png")
    
    plt.show()
