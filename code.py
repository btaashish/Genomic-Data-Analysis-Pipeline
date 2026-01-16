
import matplotlib.pyplot as plt
import numpy as np
import re

def gene_sequence_matcher(gene1_seq, gene2_seq, gene1_name="TP53", gene2_name="ACC Gene"):
    gene1_seq = re.sub(r'\s+', '', gene1_seq).upper()
    gene2_seq = re.sub(r'\s+', '', gene2_seq).upper()
    
    if not all(base in 'ACGT' for base in gene1_seq) or not all(base in 'ACGT' for base in gene2_seq):
        raise ValueError("Sequences must contain only A, C, G, and T bases")
    
    min_len = min(len(gene1_seq), len(gene2_seq))
    exact_matches = sum(gene1_seq[i] == gene2_seq[i] for i in range(min_len))
    exact_match_score = (exact_matches / min_len) * 100
    
    window_sizes = [6, 8, 10]
    all_pattern_matches = []
    
    for window_size in window_sizes:
        matches = []
        match_positions_gene1 = []
        match_positions_gene2 = []
        
        max_comp_idx = min_len - window_size + 1
        
        for i in range(max_comp_idx):
            pattern = gene1_seq[i:i+window_size]
            
            for j in range(max_comp_idx):
                if gene2_seq[j:j+window_size] == pattern:
                    matches.append(pattern)
                    match_positions_gene1.append(i)
                    match_positions_gene2.append(j)
        
        all_pattern_matches.append({
            'window_size': window_size,
            'matches': matches,
            'positions1': match_positions_gene1,
            'positions2': match_positions_gene2
        })
    
    total_patterns_found = sum(len(m['matches']) for m in all_pattern_matches)
    pattern_match_score = 0
    if total_patterns_found > 0:
        for match_data in all_pattern_matches:
            window_weight = match_data['window_size'] / sum(window_sizes)
            if max_comp_idx > 0:
                score_contribution = (len(match_data['matches']) / max_comp_idx) * 100 * window_weight
                pattern_match_score += score_contribution
    
    match_score = 0.3 * exact_match_score + 0.7 * pattern_match_score
    
    risk_base = 100 - match_score
    risk_score = (risk_base / 100) ** 0.7
    risk_score = max(0, min(1, risk_score))
    
    best_window_idx = max(range(len(all_pattern_matches)), 
                         key=lambda i: len(all_pattern_matches[i]['matches']))
    best_match_data = all_pattern_matches[best_window_idx]
    
    create_match_visualization(
        gene1_seq, gene2_seq, 
        best_match_data['positions1'], best_match_data['positions2'],
        best_match_data['window_size'], exact_match_score, pattern_match_score, 
        match_score, risk_score, gene1_name, gene2_name
    )
    
    return match_score, risk_score

def create_match_visualization(gene1, gene2, match_pos1, match_pos2, window_size, 
                            exact_match_score, pattern_match_score, 
                            overall_match, risk_score, gene1_name, gene2_name):
    plt.figure(figsize=(15, 10))
    
    display_length = min(len(gene1), len(gene2), 100)
    
    plt.subplot(3, 1, 1)
    
    match_mask = np.zeros(display_length)
    for i in range(display_length):
        if i < len(gene1) and i < len(gene2) and gene1[i] == gene2[i]:
            match_mask[i] = 1
    
    base_colors = {'A': 'green', 'C': 'blue', 'G': 'orange', 'T': 'red'}
    
    y_gene1 = 1
    y_gene2 = 0
    
    for i in range(display_length):
        if i < len(gene1):
            base1 = gene1[i]
            color1 = base_colors.get(base1, 'gray')
            is_match = (i < len(gene2) and base1 == gene2[i])
            
            if is_match:
                plt.plot(i, y_gene1, 's', color=color1, markersize=9, alpha=1.0)
            else:
                plt.plot(i, y_gene1, 'o', color=color1, markersize=6, alpha=0.7)
        
        if i < len(gene2):
            base2 = gene2[i]
            color2 = base_colors.get(base2, 'gray')
            is_match = (i < len(gene1) and base2 == gene1[i])
            
            if is_match:
                plt.plot(i, y_gene2, 's', color=color2, markersize=9, alpha=1.0)
            else:
                plt.plot(i, y_gene2, 'o', color=color2, markersize=6, alpha=0.7)
    
    plt.bar(range(display_length), 0.2 * match_mask, bottom=-0.3, color='darkgreen', alpha=0.5, width=1)
    
    plt.yticks([y_gene2, y_gene1], [gene2_name, gene1_name])
    plt.xlabel('Base Position')
    plt.title(f'Exact Base Matches Between Gene Sequences - {exact_match_score:.1f}% Match')
    plt.xlim(-1, display_length)
    
    legend_elements = [
        plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='green', markersize=8, label='A'),
        plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='blue', markersize=8, label='C'),
        plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='orange', markersize=8, label='G'),
        plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='red', markersize=8, label='T'),
        plt.Line2D([0], [0], marker='s', color='w', markerfacecolor='gray', markersize=8, label='Exact Match'),
    ]
    plt.legend(handles=legend_elements, loc='upper right', ncol=5)
    
    plt.subplot(3, 1, 2)
    
    gene1_in_pattern = np.zeros(display_length)
    gene2_in_pattern = np.zeros(display_length)
    
    for idx, pos1 in enumerate(match_pos1):
        pos2 = match_pos2[idx]
        for offset in range(window_size):
            if pos1 + offset < display_length:
                gene1_in_pattern[pos1 + offset] = 1
            if pos2 + offset < display_length:
                gene2_in_pattern[pos2 + offset] = 1
    
    for i in range(display_length):
        if i < len(gene1):
            base_color = base_colors.get(gene1[i], 'gray')
            in_pattern = gene1_in_pattern[i] > 0
            
            if in_pattern:
                plt.plot(i, y_gene1, 's', color=base_color, markersize=9, alpha=1.0)
            else:
                plt.plot(i, y_gene1, 'o', color=base_color, markersize=6, alpha=0.4)
        
        if i < len(gene2):
            base_color = base_colors.get(gene2[i], 'gray')
            in_pattern = gene2_in_pattern[i] > 0
            
            if in_pattern:
                plt.plot(i, y_gene2, 's', color=base_color, markersize=9, alpha=1.0)
            else:
                plt.plot(i, y_gene2, 'o', color=base_color, markersize=6, alpha=0.4)
    
    for i, start_pos1 in enumerate(match_pos1):
        start_pos2 = match_pos2[i]
        end_pos1 = min(start_pos1 + window_size, display_length)
        end_pos2 = min(start_pos2 + window_size, display_length)
        
        if start_pos1 < display_length and start_pos2 < display_length:
            pattern = gene1[start_pos1:start_pos1+window_size]
            
            plt.plot([start_pos1-0.5, start_pos1-0.5], [y_gene1-0.2, y_gene1+0.2], 'k-', linewidth=1.5)
            plt.plot([end_pos1-0.5, end_pos1-0.5], [y_gene1-0.2, y_gene1+0.2], 'k-', linewidth=1.5)
            plt.plot([start_pos1-0.5, end_pos1-0.5], [y_gene1+0.2, y_gene1+0.2], 'k-', linewidth=1.5)
            
            plt.plot([start_pos2-0.5, start_pos2-0.5], [y_gene2-0.2, y_gene2+0.2], 'k-', linewidth=1.5)
            plt.plot([end_pos2-0.5, end_pos2-0.5], [y_gene2-0.2, y_gene2+0.2], 'k-', linewidth=1.5)
            plt.plot([start_pos2-0.5, end_pos2-0.5], [y_gene2-0.2, y_gene2-0.2], 'k-', linewidth=1.5)
            
            mid_x1 = (start_pos1 + end_pos1) / 2 - 0.5
            mid_x2 = (start_pos2 + end_pos2) / 2 - 0.5
            plt.plot([mid_x1, mid_x2], [y_gene1+0.25, y_gene2-0.25], 'k--', alpha=0.3)
            
            if i % 2 == 0 and len(pattern) <= 10:
                plt.text(start_pos1, y_gene1+0.3, pattern, fontsize=8, rotation=45)
    
    plt.yticks([y_gene2, y_gene1], [gene2_name, gene1_name])
    plt.xlabel('Base Position')
    plt.title(f'Pattern Matches (Length {window_size}) - {pattern_match_score:.1f}% Pattern Match')
    plt.xlim(-1, display_length)
    
    plt.subplot(3, 1, 3)
    
    scores = [overall_match/100, 1-risk_score, risk_score]
    labels = ['Overall Match Score', 'Health Score', 'Disease Risk']
    colors = ['#99CCFF', '#90EE90', '#FF9999']
    
    plt.bar(labels, scores, color=colors)
    plt.ylabel('Score (0-1)')
    plt.ylim(0, 1)
    plt.title('Sequence Match and Risk Assessment')
    
    plt.axhline(y=0.5, color='black', linestyle='--', alpha=0.7)
    plt.text(2.1, 0.52, 'Risk Threshold', color='black')
    
    if risk_score >= 0.5:
        risk_text = f"HIGH RISK: {risk_score:.2f}"
        text_color = 'red'
    else:
        risk_text = f"LOW RISK: {risk_score:.2f}"
        text_color = 'green'
    
    plt.figtext(0.5, 0.05, risk_text, ha='center', fontsize=14, 
                bbox={'facecolor': 'white', 'alpha': 0.8, 'pad': 10},
                color=text_color)
    
    for i, score in enumerate(scores):
        plt.text(i, score + 0.02, f'{score:.2f}', ha='center')
    
    plt.tight_layout(pad=3)
    plt.subplots_adjust(bottom=0.15)
    plt.show()

def create_sequence_visualization(gene1, gene2, match_pos1, match_pos2, window_size, 
                                match_score, risk_score, gene1_name, gene2_name):
    plt.figure(figsize=(15, 10))
    
    display_length = min(len(gene1), len(gene2), 100)
    
    plt.subplot(2, 1, 1)
    
    match_matrix = np.zeros((2, display_length))
    
    for i in range(display_length):
        if i < len(gene1) and i < len(gene2) and gene1[i] == gene2[i]:
            match_matrix[0, i] = 1
            match_matrix[1, i] = 1
    
    plt.imshow(match_matrix, aspect='auto', cmap='viridis', interpolation='none')
    plt.colorbar(label='Match Status')
    plt.yticks([0, 1], [gene1_name, gene2_name])
    plt.xlabel('Base Position')
    plt.title('Exact Base Matches Between Gene Sequences')
    
    plt.subplot(2, 1, 2)
    
    base_colors = {'A': 'green', 'C': 'blue', 'G': 'orange', 'T': 'red'}
    
    for i in range(display_length):
        if i < len(gene1):
            base_color = base_colors.get(gene1[i], 'gray')
            marker_style = 'o'
            
            is_in_pattern = False
            for pos in match_pos1:
                if pos <= i < pos + window_size:
                    is_in_pattern = True
                    break
            
            if is_in_pattern:
                markersize = 10
                plt.plot(i, 1, 's', color=base_color, markersize=markersize, alpha=1.0)
            else:
                markersize = 6
                plt.plot(i, 1, marker_style, color=base_color, markersize=markersize, alpha=0.5)
        
        if i < len(gene2):
            base_color = base_colors.get(gene2[i], 'gray')
            marker_style = 'o'
            
            is_in_pattern = False
            for pos in match_pos2:
                if pos <= i < pos + window_size:
                    is_in_pattern = True
                    break
            
            if is_in_pattern:
                markersize = 10
                plt.plot(i, 0, 's', color=base_color, markersize=markersize, alpha=1.0)
            else:
                markersize = 6
                plt.plot(i, 0, marker_style, color=base_color, markersize=markersize, alpha=0.5)
    
    for i, start_pos1 in enumerate(match_pos1):
        start_pos2 = match_pos2[i]
        if start_pos1 < display_length and start_pos2 < display_length:
            pattern = gene1[start_pos1:start_pos1+window_size]
            plt.plot([start_pos1, start_pos1+window_size-1], [1, 1], 'k-', linewidth=2)
            plt.plot([start_pos2, start_pos2+window_size-1], [0, 0], 'k-', linewidth=2)
            
            mid_x1 = start_pos1 + window_size/2 - 0.5
            mid_x2 = start_pos2 + window_size/2 - 0.5
            plt.plot([mid_x1, mid_x2], [1, 0], 'k--', alpha=0.3)
            
            if len(pattern) >= 6:
                plt.text(start_pos1, 1.1, pattern, fontsize=8, rotation=45)
    
    plt.yticks([0, 1], [gene2_name, gene1_name])
    plt.xlabel('Base Position')
    plt.title('Pattern Matches Between Gene Sequences')
    plt.xlim(-1, display_length)
    
    legend_elements = [
        plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='green', markersize=8, label='A'),
        plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='blue', markersize=8, label='C'),
        plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='orange', markersize=8, label='G'),
        plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='red', markersize=8, label='T'),
        plt.Line2D([0], [0], marker='s', color='w', markerfacecolor='gray', markersize=8, label='Match'),
    ]
    plt.legend(handles=legend_elements, loc='upper right')
    
    plt.subplot(2, 1, 2)
    
    scores = [match_score/100, risk_score]
    labels = ['Sequence Match Score', 'Disease Risk Score']
    colors = ['#99CCFF', '#FF9999']
    
    plt.bar(labels, scores, color=colors)
    plt.ylabel('Score (0-1)')
    plt.ylim(0, 1)
    plt.title('Sequence Match and Risk Assessment')
    
    plt.axhline(y=0.5, color='black', linestyle='--', alpha=0.7)
    plt.text(0.1, 0.52, 'Risk Threshold', color='black')
    
    if risk_score >= 0.5:
        risk_text = f"HIGH RISK: {risk_score:.2f}"
        text_color = 'red'
    else:
        risk_text = f"LOW RISK: {risk_score:.2f}"
        text_color = 'green'
    
    plt.figtext(0.5, 0.05, risk_text, ha='center', fontsize=14, 
                bbox={'facecolor': 'white', 'alpha': 0.8, 'pad': 10},
                color=text_color)
    
    plt.tight_layout(pad=3)
    plt.subplots_adjust(bottom=0.15)
    plt.show()

def analyze_gene_sequences(gene1_sequence, gene2_sequence, gene1_name="TP53", gene2_name="ACC Gene"):
    print(f"Analyzing {gene1_name} and {gene2_name} sequences for matching patterns and risk...")
    match_score, risk_score = gene_sequence_matcher(gene1_sequence, gene2_sequence, gene1_name, gene2_name)
    
    print("\nResults:")
    print(f"Overall Match Score: {match_score:.2f}%")
    print(f"Risk Score: {risk_score:.4f}")
    print(f"Risk Assessment: {'HIGH RISK' if risk_score >= 0.5 else 'LOW RISK'}")
    
    print("\nA visualization has been generated showing:")
    print("1. Exact base-by-base matches between sequences")
    print("2. Longer pattern matches between sequences")
    print("3. Disease risk assessment based on matching patterns")
    
    return match_score, risk_score

if __name__ == "__main__":
    normal_gene1 = """
    ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCAGACCTATGGAAAC
    TACTTCCTGAAAACAACGTTCTGTCCCCCTTGCCGTCCCAAGCAATGGATGATTTGATGCTGTCCCCGGACGA
    """
    
    normal_gene2 = """
    CCAAGCCATGGCATCGTTGAAGGGTAAGGCCGGCGGCTGTGCGGACCGGGCTTGCGGCGCGGCAGGAGCTGGG
    TAGACGGCCGCTGAGTGGCGGCGGCGTCGAGCCCCGCAGCTGCGGGGTCTGAGCCTCCCATGCAGAACCTGTC
    """
    print("Example 1: Testing with normal gene sequences")
    analyze_gene_sequences(normal_gene1, normal_gene2, "TP53", "ACC Gene")